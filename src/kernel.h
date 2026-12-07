/*
 *	Copyright (c) 2023-2026, Signaloid.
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

#pragma once

#include <stdlib.h>
#include <stdbool.h>

/*
 *	Input distribution index.
 *
 *	The sole input is the incident photon beam energy (MeV).  By default it
 *	is drawn from a Gaussian representing a 1 % linac energy spread.  In UxHw
 *	single-shot mode the Gaussian is distributional; in Monte Carlo mode the
 *	compat library returns one sample per iteration.  The user may override
 *	with a fixed value via the --beam-energy flag.
 */
typedef enum
{
	kInputDistributionIndexBeamEnergyMeV = 0,
	kInputDistributionIndexMax,
} InputDistributionIndex;

/*
 *	Output distribution index.
 *
 *	Each photon history gives:
 *	  S=0  Depth of the photon's first interaction vertex (cm).
 *	        Exponentially distributed for a parallel beam; in UxHw mode
 *	        carries the beam-energy distribution propagated through the NIST XCOM
 *	        cross-section table.
 *	  S=1  Total energy deposited by this photon history (MeV), accumulated
 *	        across all Compton and photoelectric interactions.
 */
typedef enum
{
	kOutputDistributionIndexDepthOfFirstInteractionCm = 0,
	kOutputDistributionIndexTotalEnergyDepositedMeV,
	kOutputDistributionIndexMax,
} OutputDistributionIndex;

/*
 *	Default beam energy distribution parameters.
 *	Nominal energy: 6.0 MeV; Gaussian spread: 0.06 MeV (1 %).
 */
#define kDemoSpecificConstantBeamEnergyGaussianMeanMeV      (6.0)
#define kDemoSpecificConstantBeamEnergyGaussianStdDevMeV    (0.06)

/**
 *	@brief	Inputs consumed by the kernels. The caller populates it from the
 *		command-line arguments (and from the input CSV file, if given), so
 *		the kernels do not depend on the demo's `CommandLineArguments`.
 */
typedef struct
{
	double  inputVariables[kInputDistributionIndexMax];     /* Fixed input values (from `--beam-energy` or the input file). */
	bool    isInputVariableSet[kInputDistributionIndexMax]; /* An input is drawn from its default distribution unless its entry is true. */
} KernelParameters;

/**
 *	@brief	Beam energy for one photon history. A fixed value given on the
 *		command line (or read from a CSV file) is returned as is.
 *		Otherwise the beam energy is drawn from a Gaussian that models a
 *		1 % linac energy spread. On a Signaloid core
 *		`UxHwDoubleGaussDist` returns the full distribution. In a native
 *		build the compatibility layer returns one sample per call.
 *
 *	@param	parameters	: The kernel inputs.
 *	@return	double		: The beam energy (MeV).
 */
double
drawBeamEnergyMeV(const KernelParameters * parameters);

/**
 *	@brief	UxHw-mode calculation kernel. Transports one photon history with the
 *		beam energy as a distribution, so a single pass gives the full
 *		distributional outputs. Writes both outputs into `outputVariables`
 *		and the selected output (or the total energy deposited when all
 *		outputs are selected) into `monteCarloOutputSamples[0]`.
 *
 *	@param	parameters		: The kernel inputs.
 *	@param	outputSelect		: Output to compute, or `kOutputDistributionIndexMax` for all outputs.
 *	@param	outputVariables		: Array of size `kOutputDistributionIndexMax` to fill.
 *	@param	monteCarloOutputSamples	: Single-element array for the distributional result.
 *	@return	double			: Returns the value in `monteCarloOutputSamples[0]`.
 */
double
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);

/**
 *	@brief	Monte Carlo calculation kernel. Transports photon histories until
 *		`numberOfMonteCarloIterations` valid samples of
 *		the selected output are in `monteCarloOutputSamples`. Histories
 *		whose selected output is not finite are rejected and re-drawn.
 *		Writes the last sample into `outputVariables`. Needs a single
 *		selected output. Exits with an error if too few histories are
 *		accepted.
 *
 *	@param	parameters			: The kernel inputs.
 *	@param	outputSelect			: Output to compute. Must be a single output.
 *	@param	numberOfMonteCarloIterations	: Number of valid samples to collect.
 *	@param	outputVariables			: Array of size `kOutputDistributionIndexMax` to fill.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles, filled with samples.
 *	@return	double				: Returns the last sample of the selected output.
 */
double
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);
