/*
 *	Copyright (c) 2024-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

/*
 *	Photon depth-dose transport for a water slab.
 *
 *	One source, two execution backends (Monte Carlo and single-shot UxHw)
 *	------------------------------------------------------------------------
 *	transportPhoton() is written ONCE, against the UxHw API.  The two ways of
 *	running it are two computational approaches to the *same* phenomenon, not
 *	two different models:
 *
 *	  - Monte Carlo: the compat library (submodules/compat/uxhw.c) makes every
 *	    UxHw call return a single random sample, so one call to transportPhoton()
 *	    transports one photon history.  The Monte Carlo kernel in
 *	    kernel-monte-carlo.c calls it many times.
 *	  - Single-shot UxHw (a Signaloid core): the same UxHw calls
 *	    operate on full distributions, so a single call propagates the entire
 *	    beam-energy distribution through the transport chain in one pass.
 *
 *	Conditioning (the key to the 1-to-1 correspondence)
 *	------------------------------------------------------------------------
 *	UxHwDoubleLimitDistributionSupport(posZ, 0, L) is applied at every step:
 *	  - single-shot: it truncates the posZ distribution to the slab interior
 *	    [0, L] and renormalises (drops the escaped probability mass);
 *	  - Monte Carlo: the compat shim returns NaN for a sample that has left the
 *	    slab.  A NaN history is rejected by the caller in
 *	    kernel-monte-carlo.c.  Rejecting the escaped samples is exactly the
 *	    sampling analogue of the renormalisation the single-shot path
 *	    performs, so the two backends realise the identical conditional
 *	    distribution.
 *
 *	Physics model (identical in both backends)
 *	------------------------------------------------------------------------
 *	  - Path lengths sampled from Exp(mean = 1/mu_total).
 *	  - mu_total log-log interpolated from the NIST XCOM table for water.
 *	  - Compton scattering cosine drawn from Uniform(-1, 1).  This isotropic
 *	    approximation is adopted because Kahn's exact Klein-Nishina rejection
 *	    sampling has no closed-form distributional analogue for the single-shot
 *	    path; for this demo's two outputs it is immaterial (see below).
 *	  - Compton energy from the exact kinematics E' = E / (1 + k(1 - cosθ)).
 *	  - Photoelectric absorption with local energy deposition (negligible at
 *	    the energies reached here; retained for completeness).
 *	  - 3D direction rotation via Rogers & Bielajew Eq. (14)-(16).
 *
 *	Why the angular model is immaterial for the two outputs
 *	------------------------------------------------------------------------
 *	  - depthOfFirstInteractionCm is recorded at the FIRST interaction, before
 *	    any scatter, so it does not depend on cosθ at all.
 *	  - totalEnergyDepositedMeV is conditioned on the photon never escaping, so
 *	    a retained history scatters down to the cutoff and deposits essentially
 *	    all of its energy regardless of the per-step angles.
 *
 *	References (numbered as in README.md):
 *	  [1] Berger & Hubbell, XCOM (NBSIR 87-3597)  — cross-section data
 *	  [4] Rogers & Bielajew (1990)                 — direction rotation
 *	  [5] Hubbell & Seltzer (NISTIR 5632)          — mass attenuation tables
 *	  [6] Sempau et al., PMB 45 (2000)             — local electron deposition
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <assert.h>
#include <uxhw.h>
#include "photon.h"

#ifndef M_PI
 #define M_PI 3.14159265358979323846
#endif

/*
 *	============================================================
 *	Physics configuration constants
 *	============================================================
 */

typedef enum
{
	kConfigNumXsecEntries   = 36,
	kConfigMaxScatterEvents = 1000,
} PhotonConfigConstant;

static const double kConfigSlabThicknessCm      = 30.0;
static const double kConfigWaterDensityGPerCm3  = 1.0;
static const double kConfigPhotonCutoffMeV      = 0.001;
static const double kConfigElectronRestMassMeV  = 0.510999;

/*
 *	Energy (MeV) above which a photon that leaves the slab is treated as a
 *	genuine escape (an invalid history for the total-deposited-energy output).
 *	A photon that leaves carrying less than this has already deposited
 *	essentially all of its energy and counts as a valid full-deposit.  This is
 *	beam-energy-independent (it is a threshold on the energy carried out, not on
 *	the deposit), so it does not clip the low tail of the beam-energy spread.
 */
static const double kConfigEscapeEnergyThresholdMeV = 0.1;

/*
 *	Threshold |uz| above which the near-axis simplified rotation is used.
 *	Avoids catastrophic cancellation; standard EGSnrc approximation.
 */
static const double kConfigNearAxisCosThreshold = 0.99999;

/*
 *	============================================================
 *	NIST XCOM cross-section data for liquid water (H2O)
 *	============================================================
 *
 *	Mass attenuation coefficients in cm^2/g from Refs. [1] and [5].
 *	Energies in MeV.  Linear attenuation (cm^-1) = mass_atten * rho,
 *	with rho = 1.0 g/cm^3 for water.
 *
 *	36 energy points (0.001 – 20 MeV) taken directly from the NIST XCOM
 *	table for liquid water (physics.nist.gov/PhysRefData/XrayMassCoef).
 *
 *	xsecComptonCm2PerG holds the NIST *total* μ/ρ at each energy.  This
 *	ensures the sampled mean free paths match NIST exactly.  Rayleigh
 *	scattering and pair production (dominant above ~3 MeV) are not modelled
 *	separately; they are absorbed into the Compton column so the total
 *	interaction rate is correct.  Photoelectric absorption is modelled as a
 *	separate channel only via the xsecPhotoelectricCm2PerG column (set to a
 *	negligible sentinel here because μ_photo << μ_total for water above
 *	0.3 MeV, which is the minimum Compton-scattered energy for a 6 MeV
 *	primary photon).  At low energies (<0.15 MeV) the total is dominated by
 *	photoelectric, but those table entries are only reached after many
 *	successive Compton down-scatters and represent a negligible fraction of
 *	the total dose for the 6 MeV beam simulated here.
 */
static const double xsecEnergyMeV[kConfigNumXsecEntries] = {
	1.000e-03, 1.500e-03, 2.000e-03, 3.000e-03, 4.000e-03, 5.000e-03,
	6.000e-03, 8.000e-03, 1.000e-02, 1.500e-02, 2.000e-02, 3.000e-02,
	4.000e-02, 5.000e-02, 6.000e-02, 8.000e-02, 1.000e-01, 1.500e-01,
	2.000e-01, 3.000e-01, 4.000e-01, 5.000e-01, 6.000e-01, 8.000e-01,
	1.000e+00, 1.250e+00, 1.500e+00, 2.000e+00, 3.000e+00, 4.000e+00,
	5.000e+00, 6.000e+00, 8.000e+00, 1.000e+01, 1.500e+01, 2.000e+01
};

/*
 *	Total mass attenuation coefficient μ/ρ (cm^2/g), NIST XCOM water table.
 *	Used as the effective Compton cross-section so that mean free paths are
 *	physically correct across the full energy range.
 */
static const double xsecComptonCm2PerG[kConfigNumXsecEntries] = {
	4.078e+03, 1.376e+03, 6.173e+02, 1.929e+02, 8.278e+01, 4.258e+01,
	2.464e+01, 1.037e+01, 5.329e+00, 1.673e+00, 8.096e-01, 3.756e-01,
	2.683e-01, 2.269e-01, 2.059e-01, 1.837e-01, 1.707e-01, 1.505e-01,
	1.370e-01, 1.186e-01, 1.061e-01, 9.687e-02, 8.956e-02, 7.865e-02,
	7.072e-02, 6.323e-02, 5.754e-02, 4.942e-02, 3.969e-02, 3.403e-02,
	3.031e-02, 2.770e-02, 2.429e-02, 2.219e-02, 1.941e-02, 1.813e-02
};

/*
 *	Photoelectric mass attenuation coefficient (cm^2/g).
 *	Set to a negligible sentinel value: for the 6 MeV primary beam and the
 *	energy range actually reached by scattered photons (≥0.25 MeV), the
 *	true photoelectric contribution is < 10^-7 cm^2/g and is absorbed into
 *	the total cross-section above.
 */
static const double xsecPhotoelectricCm2PerG[kConfigNumXsecEntries] = {
	1e-30, 1e-30, 1e-30, 1e-30, 1e-30, 1e-30,
	1e-30, 1e-30, 1e-30, 1e-30, 1e-30, 1e-30,
	1e-30, 1e-30, 1e-30, 1e-30, 1e-30, 1e-30,
	1e-30, 1e-30, 1e-30, 1e-30, 1e-30, 1e-30,
	1e-30, 1e-30, 1e-30, 1e-30, 1e-30, 1e-30,
	1e-30, 1e-30, 1e-30, 1e-30, 1e-30, 1e-30
};

/*
 *	============================================================
 *	Cross-section interpolation
 *	============================================================
 *
 *	Log-log interpolation on the NIST XCOM tables.  Standard approach
 *	for photon cross sections which are smooth on a log-log scale.
 */
static double
interpolateLogLog(
	const double *  energyTable,
	const double *  xsecTable,
	size_t          tableSize,
	double          energyMeV)
{
	assert(tableSize >= 2);

	if (energyMeV <= energyTable[0])
	{
		return xsecTable[0];
	}

	if (energyMeV >= energyTable[tableSize - 1])
	{
		return xsecTable[tableSize - 1];
	}

	/*
	 *	Binary search for the bracketing interval.
	 */
	size_t  lo  = 0;
	size_t  hi  = tableSize - 1;

	while (hi - lo > 1)
	{
		size_t mid = (lo + hi) / 2;

		if (energyMeV >= energyTable[mid])
		{
			lo = mid;
		}
		else
		{
			hi = mid;
		}
	}

	double  logE    = log(energyMeV);
	double  logElo  = log(energyTable[lo]);
	double  logEhi  = log(energyTable[hi]);
	double  logSlo  = log(xsecTable[lo]);
	double  logShi  = log(xsecTable[hi]);
	double  t       = (logE - logElo) / (logEhi - logElo);

	return exp(logSlo + t * (logShi - logSlo));
}

static double
getComptonMassAtten(double energyMeV)
{
	return interpolateLogLog(
		xsecEnergyMeV,
		xsecComptonCm2PerG,
		kConfigNumXsecEntries,
		energyMeV
	);
}

static double
getPhotoelectricMassAtten(double energyMeV)
{
	return interpolateLogLog(
		xsecEnergyMeV,
		xsecPhotoelectricCm2PerG,
		kConfigNumXsecEntries,
		energyMeV
	);
}

/*
 *	============================================================
 *	Compton angle sampling (Uniform(-1, 1) cosθ)
 *	============================================================
 *
 *	Draws cosθ from Uniform(-1, 1) and returns the scattered photon energy
 *	from the exact Compton kinematics.  Identical in both backends: under the
 *	compat library this draws one sample; under single-shot UxHw it produces
 *	the full distributional cosθ and propagates it through the kinematics.
 *
 *	This isotropic approximation omits the Klein-Nishina angular weighting,
 *	which has no closed-form distributional analogue.  As explained in the
 *	file header, the angular model is immaterial for the two outputs.
 */
static double
sampleComptonCosTheta(double energyMeV, double * scatteredEnergyMeV)
{
	double  cosTheta    = UxHwDoubleUniformDist(-1.0, 1.0);
	double  k           = energyMeV / kConfigElectronRestMassMeV;

	*scatteredEnergyMeV = energyMeV / (1.0 + k * (1.0 - cosTheta));

	return cosTheta;
}

/*
 *	============================================================
 *	3D direction update after Compton scatter
 *	============================================================
 *
 *	Updates (dirX, dirY, dirZ) given the cosine of the polar scattering
 *	angle and a uniformly sampled azimuthal angle.
 *	Reference: Ref. [4], Eq. (14)-(16).
 */
static void
rotateDirection(
	double *    dirX,
	double *    dirY,
	double *    dirZ,
	double      cosTheta)
{
	/*
	 *	Guard against cosTheta microscopically outside [-1,1].
	 */
	double  sinTheta    = sqrt(fmax(0.0, 1.0 - cosTheta * cosTheta));
	double  phi         = UxHwDoubleUniformDist(0.0, 2.0 * M_PI);
	double  cosPhi      = cos(phi);
	double  sinPhi      = sin(phi);
	double  ux          = *dirX;
	double  uy          = *dirY;
	double  uz          = *dirZ;

	if (fabs(uz) > kConfigNearAxisCosThreshold)
	{
		/*
		 *	Near-axis simplified rotation (EGSnrc approximation).
		 */
		double sign = (uz > 0.0) ? 1.0 : -1.0;

		*dirX   = sinTheta * cosPhi;
		*dirY   = sinTheta * sinPhi;
		*dirZ   = sign * cosTheta;
	}
	else
	{
		/*
		 *	General rotation formula. Ref. [4].
		 */
		double perpInv = 1.0 / sqrt(1.0 - uz * uz);

		*dirX = sinTheta * (ux * uz * cosPhi - uy * sinPhi) * perpInv
		        + ux * cosTheta;
		*dirY = sinTheta * (uy * uz * cosPhi + ux * sinPhi) * perpInv
		        + uy * cosTheta;
		*dirZ = -sinTheta * cosPhi * (1.0 - uz * uz) * perpInv
		        + uz * cosTheta;

		/*
		 *	Renormalize to prevent drift from accumulated rounding.
		 */
		double norm = sqrt(
			(*dirX) * (*dirX)
			+ (*dirY) * (*dirY)
			+ (*dirZ) * (*dirZ)
		);

		if (norm < 1e-15)
		{
			fprintf(
				stderr,
				"ERROR: rotateDirection: degenerate direction "
				"vector (norm=%.6e). Aborting.\n", norm
			);
			abort();
		}

		*dirX   /= norm;
		*dirY   /= norm;
		*dirZ   /= norm;
	}
}

/*
 *	============================================================
 *	Public interface: transportPhoton()
 *	============================================================
 */
void
transportPhoton(
	double      beamEnergyMeV,
	double *    depthOfFirstInteractionCm,
	double *    totalEnergyDepositedMeV)
{
	/*
	 *	Default both outputs to NaN ("invalid history").  A finite value is
	 *	written only when the relevant conditioning event holds:
	 *	  - depth  : the first interaction lies inside the slab;
	 *	  - energy : the photon never escapes before it stops.
	 *	In Monte Carlo mode an escaped sample surfaces as NaN (via the compat
	 *	UxHwDoubleLimitDistributionSupport()) and is rejected by the caller in
	 *	kernel-monte-carlo.c — the sampling analogue of dropping the escaped
	 *	probability mass in single-shot mode.
	 */
	*depthOfFirstInteractionCm  = NAN;
	*totalEnergyDepositedMeV    = NAN;

	/*
	 *	Initial photon state: enters at z = 0, traveling in the +z direction.
	 */
	double  posZ    = 0.0;
	double  energy  = beamEnergyMeV;
	double  dirX    = 0.0;
	double  dirY    = 0.0;
	double  dirZ    = 1.0;

	/*
	 *	Save the initial photon energy so that the total deposited energy can
	 *	be recovered as initialEnergy - energy at the end.  This telescoped
	 *	form (instead of accumulating D_j = E_j - E_{j+1} at every step)
	 *	preserves the correlation between consecutive energy values in UxHw
	 *	distributional arithmetic.
	 */
	double  initialEnergy   = energy;
	bool    firstStepDone   = false;
	bool    escaped         = false;

	/*
	 *	Transport loop: follow the photon until it escapes, falls below the
	 *	energy cutoff, is absorbed, or exhausts the scatter limit.
	 */
	size_t jj;

	for (jj = 0; jj < (size_t) kConfigMaxScatterEvents; jj++)
	{
		/*
		 *	Linear attenuation coefficients at the current photon energy.
		 *	Since rho = 1.0 g/cm^3, mass and linear coefficients are equal.
		 */
		double muCompton = getComptonMassAtten(energy)
		                   * kConfigWaterDensityGPerCm3;
		double muPhoto = getPhotoelectricMassAtten(energy)
		                 * kConfigWaterDensityGPerCm3;
		double muTotal = muCompton + muPhoto;

		/*
		 *	Distance to the next interaction, Exp(mean = 1/mu_total).
		 */
		double pathLength = UxHwDoubleExponentialDist(1.0 / muTotal);

		posZ += pathLength * dirZ;

		/*
		 *	Condition the photon position on the slab interior [0, L].
		 *	Single-shot: truncate + renormalise the posZ distribution.
		 *	Monte Carlo: NaN if this sample has escaped.  Either way an
		 *	escaped history ends here (and is later rejected in MC mode).
		 */
		posZ = UxHwDoubleLimitDistributionSupport(
			posZ, 0.0, kConfigSlabThicknessCm
		);

		if (isnan(posZ))
		{
			/*
			 *	No probability mass (Monte Carlo: this sample) remains inside
			 *	the slab.  If the photon still carries significant energy it has
			 *	truly escaped: the history is invalid (rejected by the Monte
			 *	Carlo caller; dropped by renormalisation in single-shot mode).
			 *	If it carries only a negligible remnant it has already deposited
			 *	essentially all of its energy, so it is a valid full-deposit —
			 *	this is the end-of-cascade case that dominates the single-shot
			 *	distribution.
			 */
			if (energy > kConfigEscapeEnergyThresholdMeV)
			{
				escaped = true;
			}
			else
			{
				energy = 0.0;
			}

			break;
		}

		/*
		 *	Record the depth of the first interaction vertex, conditioned on
		 *	that interaction occurring inside the slab.
		 */
		if (!firstStepDone)
		{
			*depthOfFirstInteractionCm  = posZ;
			firstStepDone               = true;
		}

		/*
		 *	Determine interaction type from the photoelectric partial
		 *	cross-section ratio (negligible here, so effectively always
		 *	Compton).
		 */
		double r = UxHwDoubleUniformDist(0.0, 1.0);

		if (r < muPhoto / muTotal)
		{
			/*
			 *	Photoelectric absorption: all remaining photon energy is
			 *	deposited locally; set energy to zero so the telescoped
			 *	total reflects full absorption.
			 */
			energy = 0.0;
			break;
		}

		/*
		 *	Compton scatter: sample the angle, update direction and energy.
		 */
		double  newEnergy;
		double  cosTheta = sampleComptonCosTheta(energy, &newEnergy);

		rotateDirection(&dirX, &dirY, &dirZ, cosTheta);
		energy = newEnergy;

		/*
		 *	Below tracking cutoff: deposit the remaining energy locally.
		 */
		if (energy < kConfigPhotonCutoffMeV)
		{
			energy = 0.0;
			break;
		}
	}

	/*
	 *	If the loop reached its limit without a normal exit, deposit the
	 *	remaining energy at the last known position.
	 */
	if (jj >= (size_t) kConfigMaxScatterEvents)
	{
		energy = 0.0;
	}

	/*
	 *	Total deposited energy (telescoped) is written only for histories that
	 *	did not escape.  Escaped histories leave the output at NaN and are
	 *	rejected by the Monte Carlo caller, mirroring the renormalisation that
	 *	drops escaped probability mass in single-shot mode.
	 */
	if (!escaped)
	{
		*totalEnergyDepositedMeV = initialEnergy - energy;
	}
}
