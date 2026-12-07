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

#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include "kernel-monte-carlo.h"
#include "kernel.h"
#include "common.h"
#include "photon.h"

double
sampleAcceptedHistoriesMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    monteCarloOutputSamples)
{
	const uint64_t maxAttempts = (uint64_t) numberOfMonteCarloIterations * kMonteCarloAttemptsPerSample
	                             + kMonteCarloExtraAttempts;
	size_t      collected   = 0;
	uint64_t    attempts    = 0;
	double      sample      = 0.0;

	/*
	 *	A history whose selected output is not finite (NaN) failed the
	 *	conditioning event of that output: its first interaction escaped the
	 *	slab, or it escaped before depositing. Rejecting and re-drawing such
	 *	histories is the sampling analogue of the probability mass that
	 *	`UxHwDoubleLimitDistributionSupport` drops and renormalises away in
	 *	UxHw mode. The Monte Carlo samples then realise the same conditional
	 *	distribution as the UxHw kernel.
	 */
	while (collected < numberOfMonteCarloIterations)
	{
		double historyOutputs[kOutputDistributionIndexMax];

		attempts++;

		if (attempts > maxAttempts)
		{
			fatal(
				"Error: Monte Carlo acceptance too low. Collected %zu of %zu samples after %" PRIu64 " attempts.",
				collected,
				numberOfMonteCarloIterations,
				attempts - 1
			);
		}

		transportPhoton(
			drawBeamEnergyMeV(parameters),
			&historyOutputs[kOutputDistributionIndexDepthOfFirstInteractionCm],
			&historyOutputs[kOutputDistributionIndexTotalEnergyDepositedMeV]
		);
		sample = historyOutputs[outputSelect];

		if (isfinite(sample))
		{
			monteCarloOutputSamples[collected] = sample;
			collected++;
		}
	}

	return sample;
}
