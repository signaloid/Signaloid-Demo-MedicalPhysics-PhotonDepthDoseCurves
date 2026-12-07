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

#include <uxhw.h>
#include "kernel.h"
#include "kernel-uxhw.h"
#include "kernel-monte-carlo.h"

double
drawBeamEnergyMeV(const KernelParameters * parameters)
{
	if (parameters->isInputVariableSet[kInputDistributionIndexBeamEnergyMeV])
	{
		return parameters->inputVariables[kInputDistributionIndexBeamEnergyMeV];
	}

	return UxHwDoubleGaussDist(
		kDemoSpecificConstantBeamEnergyGaussianMeanMeV,
		kDemoSpecificConstantBeamEnergyGaussianStdDevMeV
	);
}

double
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	/*
	 *	One pass gives both outputs. The single-element sample array holds
	 *	the selected output, or the total energy deposited when all outputs
	 *	are selected.
	 */
	transportBeamDistributionUxHw(parameters, outputVariables);

	if (outputSelect < kOutputDistributionIndexMax)
	{
		monteCarloOutputSamples[0] = outputVariables[outputSelect];
	}
	else
	{
		monteCarloOutputSamples[0] = outputVariables[kOutputDistributionIndexTotalEnergyDepositedMeV];
	}

	return monteCarloOutputSamples[0];
}

double
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	outputVariables[outputSelect] = sampleAcceptedHistoriesMonteCarlo(
		parameters,
		outputSelect,
		numberOfMonteCarloIterations,
		monteCarloOutputSamples
	);

	return outputVariables[outputSelect];
}
