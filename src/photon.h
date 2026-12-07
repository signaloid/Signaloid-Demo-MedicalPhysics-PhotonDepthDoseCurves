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

#pragma once

#include <stdbool.h>

/**
 *	@brief	Transport one photon history through a water slab.
 *
 *	@details
 *	Written once against the UxHw API.  Under the compat library (Monte Carlo)
 *	each UxHw call returns a single sample, so one invocation transports one
 *	photon history; under single-shot UxHw the same calls operate on full
 *	distributions, so one invocation propagates the whole beam-energy
 *	distribution through the transport chain.  Path lengths use
 *	`UxHwDoubleExponentialDist`, interaction-type and azimuthal-angle draws use
 *	`UxHwDoubleUniformDist`, the Compton scattering cosine is drawn from
 *	Uniform(−1, 1), and `UxHwDoubleLimitDistributionSupport` conditions the
 *	photon position on the slab interior at every step.
 *
 *	The function outputs two scalars (distributional under single-shot UxHw),
 *	each defaulting to NaN for an "invalid" history:
 *	  - `depthOfFirstInteractionCm`: z-coordinate of the photon's first
 *	    interaction vertex (cm), conditioned on that interaction occurring
 *	    inside the slab.  NaN when the first interaction would lie beyond the
 *	    slab (Monte Carlo: the caller rejects such samples).
 *	  - `totalEnergyDepositedMeV`: total energy deposited by this history (MeV),
 *	    conditioned on the photon never escaping the slab.  NaN for an escaped
 *	    history (Monte Carlo: the caller rejects such samples).
 *
 *	@param	beamEnergyMeV		: Incident photon energy (MeV).  May be
 *	                                  distributional under single-shot UxHw.
 *	@param	depthOfFirstInteractionCm : Output: depth of first interaction (cm).
 *	@param	totalEnergyDepositedMeV   : Output: total energy deposited (MeV).
 */
void
transportPhoton(
	double      beamEnergyMeV,
	double *    depthOfFirstInteractionCm,
	double *    totalEnergyDepositedMeV);
