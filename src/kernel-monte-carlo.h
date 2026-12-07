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

#include <stdlib.h>
#include "kernel.h"

/*
 *	Limits for the Monte Carlo rejection loop. Allow up to
 *	`kMonteCarloAttemptsPerSample` histories per requested sample, plus
 *	`kMonteCarloExtraAttempts`, before giving up.
 */
typedef enum
{
	kMonteCarloAttemptsPerSample    = 1000,
	kMonteCarloExtraAttempts        = 1000000,
} MonteCarloAttemptLimit;

/**
 *	@brief	Transport photon histories, one beam-energy sample each, until
 *		`numberOfMonteCarloIterations` histories have a finite value of the
 *		selected output, and store those values in
 *		`monteCarloOutputSamples`. Histories whose selected output is not
 *		finite are rejected and re-drawn. Exits with an error if too few
 *		histories are accepted.
 *
 *	@param	parameters			: The kernel inputs.
 *	@param	outputSelect			: Output to sample. Must be a single output.
 *	@param	numberOfMonteCarloIterations	: Number of accepted samples to collect.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles, filled with samples.
 *	@return	double				: Returns the last accepted sample.
 */
double
sampleAcceptedHistoriesMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    monteCarloOutputSamples);
