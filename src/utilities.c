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

#include <math.h>
#include <ctype.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <errno.h>
#include <uxhw.h>
#include <assert.h>
#include "utilities.h"
#include "common.h"

void
printUsage(void)
{
	fprintf(
		stderr,
		"Photon depth-dose Monte Carlo for a water slab (6 MeV beam).\n"
		"\n"
		"Each photon history gives:\n"
		"  -S 0  Depth of first interaction (cm)\n"
		"  -S 1  Total energy deposited per history (MeV)\n"
		"\n"
	);
	printCommonUsage();
	fprintf(
		stderr,
		"	[-e, --beam-energy <beam energy in MeV : double "
		"(Default: Gauss(%.3f, %.4f))>]\n"
		"\n"
		"In UxHw mode (no -M flag):\n"
		"  Beam energy is a Gaussian distribution that propagates\n"
		"  through cross-section lookup to give a distributional depth.\n"
		"\n"
		"In Monte Carlo mode (-M N, needs -S 0 or -S 1):\n"
		"  Each iteration samples one beam energy from the Gaussian and\n"
		"  transports one photon history; the same UxHw-API kernel runs via\n"
		"  the GSL-backed compatibility layer. Histories conditioned out of\n"
		"  the slab are rejected and re-drawn.\n"
		"\n",
		kDemoSpecificConstantBeamEnergyGaussianMeanMeV,
		kDemoSpecificConstantBeamEnergyGaussianStdDevMeV
	);

	return;
}

/**
 *	@brief	Set default values for the command-line arguments.
 */
static CommonConstantReturnType
setDefaultCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Suppress spurious GCC warning on older compilers for the C universal
	 *	zero-initializer `{0}` applied to a struct.
	 *	See https://gcc.gnu.org/bugzilla/show_bug.cgi?id=53119.
	 */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
	*arguments = (CommandLineArguments) {
		.common             = (CommonCommandLineArguments) { 0 },
		.kernelParameters   = (KernelParameters) {
			.inputVariables     = { 0 },
			.isInputVariableSet = { false },
		},
	};
#pragma GCC diagnostic pop

	return kCommonConstantReturnTypeSuccess;
}

CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments)
{
	const char * beamEnergyArg = NULL;

	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	DemoOption options[] = {
		{
			.opt            = "e",
			.optAlternative = "beam-energy",
			.hasArg         = true,
			.foundArg       = &beamEnergyArg,
			.foundOpt       = NULL,
		},
		{ 0 },
	};

	if (parseArgs(argc, argv, &arguments->common, options) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: Parsing command-line arguments failed.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isHelpEnabled)
	{
		printUsage();
		exit(EXIT_SUCCESS);
	}

	/*
	 *	If no output is selected, compute all outputs.
	 */
	if (!arguments->common.isOutputSelected)
	{
		arguments->common.outputSelect = kOutputDistributionIndexMax;
	}

	/*
	 *	All-outputs mode is incompatible with Monte Carlo mode.
	 */
	if (arguments->common.outputSelect == kOutputDistributionIndexMax)
	{
		if (arguments->common.isMonteCarloMode)
		{
			fprintf(
				stderr,
				"Error: Please select a single output (-S 0 or -S 1) "
				"when in Monte Carlo mode.\n"
			);

			return kCommonConstantReturnTypeError;
		}
	}
	else if (arguments->common.outputSelect > kOutputDistributionIndexMax)
	{
		fprintf(stderr, "Error: Wrong output selection.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Monte Carlo mode does not support CSV input.
	 */
	if ((arguments->common.isMonteCarloMode) && (arguments->common.isInputFromFileEnabled))
	{
		fprintf(stderr, "Error: Monte Carlo mode does not support input from file.\n");

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isVerbose)
	{
		fprintf(stderr, "Warning: Verbose mode not supported. Continuing.\n");
	}

	/*
	 *	Parse beam energy override.
	 */
	if (beamEnergyArg != NULL)
	{
		double beamEnergy;

		if (parseDoubleChecked(beamEnergyArg, &beamEnergy) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: Beam energy must be a real number.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if (beamEnergy <= 0.0)
		{
			fprintf(stderr, "Error: Beam energy must be positive.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.inputVariables[kInputDistributionIndexBeamEnergyMeV]        = beamEnergy;
		arguments->kernelParameters.isInputVariableSet[kInputDistributionIndexBeamEnergyMeV]    = true;
	}

	return kCommonConstantReturnTypeSuccess;
}
