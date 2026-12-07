[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-MedicalPhysics-PhotonDepthDoseCurves#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-MedicalPhysics-PhotonDepthDoseCurves#gh-light-mode-only)

# Photon Depth-Dose Curves for Radiation Therapy Treatment Planning

A photon transport simulation for radiation therapy treatment planning that propagates the linac beam-energy distribution through a water slab.

## Overview

Radiation therapy treatment planning relies on photon transport simulations to estimate how deep photons travel into tissue and how much energy they deposit. The incident beam energy of a clinical linac is not a single value, because it has a spread of about 1 %. Traditional Monte Carlo transport codes capture this spread by sampling a beam energy for each of tens of thousands of photon histories.

This application transports a photon through a 30 cm water slab, with the incident beam energy as a Gaussian distribution (default: $6.0\,\text{MeV} \pm 1\,\%$). When running on the Signaloid Cloud Compute Engine, the application replaces the per-history beam-energy samples with direct computation on the beam-energy distribution, so a single pass through the transport chain gives the distribution of each output. The same source code also runs natively as a Monte Carlo simulation, using the UxHw® compatibility layer with the GNU Scientific Library (GSL).

### Features

This application can calculate:
- **Depth of first interaction**: Distribution of the depth at which the photon first interacts in the slab.
- **Total energy deposited**: Distribution of the energy one photon history deposits in the slab.

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-MedicalPhysics-PhotonDepthDoseCurves.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation using GSL to generate samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

On macOS, install the Xcode Command Line Tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw compatibility shim in `submodules/compat`. Run `make clean` to remove the build artifacts.

### Execution

Run in Monte Carlo mode with 10,000 photon histories for the depth of first interaction:
```bash
./demo-native-mc -M 10000 -S 0
```

The results are in `data.out`.
The first line has the execution time in microseconds.
The next lines have the 10,000 output samples.
Monte Carlo mode needs a single output (`-S 0` or `-S 1`).

> **Note:** Without `-M`, the native build evaluates the model once, with a *single sample* from the compatibility layer, so an output prints `nan` whenever that one sample escapes the slab. This is a property of the native compatibility layer, not of the model. The distributional result comes from running on the Signaloid platform. Use Monte Carlo mode (`-M N`) for a representative native result.

## Command-line options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-S` | `--select-output` | int | all outputs | Select an output: 0 = depth of first interaction, 1 = total energy deposited, 2 = all outputs |
| `-e` | `--beam-energy` | double | Gauss(6.0, 0.06) | Fixed beam energy in MeV, in place of the default Gaussian beam |
| `-i` | `--input` | string | - | Read the beam energy from a CSV file (see `inputs/README.md`). Not supported with `-M` |
| `-o` | `--output` | string | - | Write the outputs to a CSV file |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo photon histories (only needed for local execution) |
| `-T` | `--time` | flag | false | Print the execution time of the kernel |
| `-j` | `--json` | flag | false | Print the outputs in JSON format |
| `-h` | `--help` | flag | false | Display the help message |

**Note**: When running on Signaloid's platform, you do not need to set `-M`. The platform's distribution arithmetic gives the output distributions in a single execution.

## Outputs

Use `-S` to select an output:

| `-S` | Output | Type | Description |
|------|--------|------|-------------|
| 0 | `depthOfFirstInteractionCm` | Distribution | Depth of the first Compton or photoelectric interaction vertex (cm), conditioned on the photon interacting within the slab. |
| 1 | `totalEnergyDepositedMeV` | Distribution | Total energy deposited across all Compton recoil electrons and photoelectric absorption events in one photon history (MeV), conditioned on the photon not escaping the slab. |
| 2 | All outputs (default) | | |

## Model

### Photon transport

A photon enters the slab at $z = 0$ traveling in the $+z$ direction. The distance to the next interaction follows an exponential distribution:

$$L \sim \mathrm{Exp}\!\left(\frac{1}{\mu_\text{total}(E)}\right), \quad \mu_\text{total} = \rho \left(\frac{\mu_\text{Compton}}{\rho} + \frac{\mu_\text{photo}}{\rho}\right)$$

where $\rho = 1.0\,\text{g/cm}^3$ for water and the $\mu/\rho$ values are log-log interpolated from the NIST XCOM table for liquid water (36 energies, $10^{-3}$–$20\,\text{MeV}$) [1, 5]. The photon position updates as $z \leftarrow z + L \cdot u_z$, where $u_z$ is the $z$-component of the unit direction vector.

### Interaction selection

At each interaction vertex, the application selects the process in proportion to the partial cross sections:

$$P(\text{Compton}) = \frac{\mu_\text{Compton}}{\mu_\text{total}}, \qquad P(\text{photo}) = \frac{\mu_\text{photo}}{\mu_\text{total}}$$

**Photoelectric absorption** deposits all remaining photon energy locally and ends the history.

**Compton scattering** updates the photon energy using:

$$E' = \frac{E}{1 + \frac{E}{m_e c^2}(1 - \cos\theta)}$$

where $\cos\theta \sim \mathrm{Uniform}(-1, 1)$. Both execution modes use this isotropic approximation, so the Monte Carlo and distributional computations are the same model evaluated in two ways (see [One model, two backends](#one-model-two-backends)). It omits the Klein-Nishina angular weighting [2, 3], which has no closed-form distributional analogue. This does not affect the two outputs. The depth of first interaction is recorded *before* any scatter, and the conditioned total deposited energy does not depend on the per-step angles. The Rogers and Bielajew rotation formulas update the 3D direction cosines [4].

### Total deposited energy

The application computes the deposited energy as a telescoping sum:

$$E_\text{deposited} = E_0 - E_\text{final}$$

where $E_0$ is the incident beam energy and $E_\text{final}$ is the energy the photon carries out of the slab (zero for absorbed or cut-off histories). This form avoids accumulating per-step differences $\sum (E_j - E_{j+1})$, which would break the correlation between consecutive energies in distributional arithmetic.

### Not modelled

Electron transport (local deposition approximation [6]), Rayleigh scattering, pair production (dominant above ${\sim}3\,\text{MeV}$, with the NIST total $\mu/\rho$ serving as the effective cross section to keep the total interaction rate correct), and the Klein-Nishina angular weighting (isotropic $\cos\theta$ approximation). The **full unconditional depth-dose profile**, which requires tracking partial energy deposition along escaping histories, is outside the scope of a single distributional pass.

## Implementation details

### One model, two backends

`transportPhoton()` is written **once**, against the UxHw API, and runs in two ways:

- **Monte Carlo** (native build, GSL compatibility layer): every UxHw call returns one random sample, so each call transports one photon history, and the Monte Carlo kernel calls it repeatedly.
- **Distributional** (Signaloid platform): the same calls operate on full distributions, so a single call propagates the entire beam-energy distribution through the transport chain.

The two backends are therefore the **same model evaluated in two ways**, which is what makes a direct comparison of Monte Carlo and distributional results meaningful.

### Conditioning on the slab

At every step, `UxHwDoubleLimitDistributionSupport(z, 0, L)` conditions the photon position on the slab interior $[0, L]$:

$$z_1 \mid z_1 \in [0, 30\,\text{cm}]$$

In the distributional backend this truncates the position distribution and renormalizes it, dropping the escaped probability mass. In the Monte Carlo backend the compatibility layer returns `NaN` for an escaped sample, and the Monte Carlo kernel **rejects** that history, which is the sampling analogue of the same renormalization. Both backends therefore compute the same conditional distributions:

- **Depth** is the depth of first interaction *given that the photon interacts inside the slab*, the clinically meaningful conditional.
- **Total deposited energy** is conditioned on the photon never escaping with significant energy. Such a history deposits essentially all of its energy, so this output is, by construction, the beam-energy distribution propagated through the transport chain.

## Expected results

The native Monte Carlo mode emits the conditioned distribution, with escaped histories rejected, so it compares directly with the distributional result. The expected values below use the default parameters, a 6 MeV Gaussian beam ($\sigma = 1\,\%$) and a 30 cm water slab.

### Depth of first interaction

The depth of first interaction is a *full distribution*, a truncated exponential on $[0, 30]$ cm. Its theoretical conditional mean for $\mu = 0.0277\,\text{cm}^{-1}$ and $L = 30\,\text{cm}$ is

$$\mathbb{E}[z \mid z < L] = \frac{1}{\mu} - \frac{L\,e^{-\mu L}}{1 - e^{-\mu L}} = 12.95\,\text{cm},$$

and both backends should match it, with the support bounded to $[0, 30]$ cm. This spread of primary-photon penetration depths, not only its mean, is the quantity that matters for the application.

### Total energy deposited

The total deposited energy is, by construction, **nearly degenerate**. A photon conditioned on not escaping deposits essentially all of its energy, so this output collapses onto the beam-energy distribution, with a mean of about 6.0 MeV and a standard deviation of about 0.06 MeV, the 1 % beam-energy spread. Its mean and standard deviation are therefore the relevant quantities. The informative, escape-dependent **depth-dose profile** is the *unconditional* deposited energy, which is outside the scope of a single distributional pass because it needs per-history partial deposition along escaping tracks.

## Repository structure

```
.
├── README.md                    # This file
├── Makefile                     # Native Monte Carlo build (make local-build)
├── signaloid.yaml               # Signaloid platform configuration
├── inputs/                      # Input file format for -i
├── src/
│   ├── main.c                   # Entry point and output handling
│   ├── kernel.c                 # Kernel interface, beam-energy draw, kernel entry points
│   ├── kernel-uxhw.c            # UxHw kernel (one distributional pass)
│   ├── kernel-monte-carlo.c     # Monte Carlo kernel (rejects escaped histories)
│   ├── photon.c                 # Photon transport physics and NIST XCOM tables
│   ├── utilities.c              # Command-line parsing
│   └── config.mk                # Source list for the Signaloid build
└── submodules/
    ├── common/                  # Command-line parsing and output routines
    └── compat/                  # UxHw compatibility layer for native builds
```

## References

1. M. J. Berger and J. H. Hubbell, "XCOM: Photon Cross Sections on a Personal Computer," NBSIR 87-3597, National Bureau of Standards, 1987. [NIST XCOM database](https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html)
2. O. Klein and Y. Nishina, "Über die Streuung von Strahlung durch freie Elektronen nach der neuen relativistischen Quantendynamik von Dirac," Zeitschrift für Physik 52, 853–868, 1929. [doi:10.1007/BF01366453](https://doi.org/10.1007/BF01366453)
3. H. Kahn, "Applications of Monte Carlo," AECU-3259, RAND Corporation, 1954.
4. D. W. O. Rogers and A. F. Bielajew, "Monte Carlo Techniques of Electron and Photon Transport for Radiation Dosimetry," in *The Dosimetry of Ionizing Radiation*, Vol. III, Academic Press, 1990. Eq. (14)–(16).
5. J. H. Hubbell and S. M. Seltzer, "Tables of X-Ray Mass Attenuation Coefficients and Mass Energy-Absorption Coefficients," NISTIR 5632, NIST, 1995. [NIST X-ray mass attenuation tables](https://physics.nist.gov/PhysRefData/XrayMassCoef/)
6. J. Sempau, S. J. Wilderman and A. F. Bielajew, "DPM, a fast, accurate Monte Carlo code optimized for photon and electron radiotherapy treatment planning dose calculations," Physics in Medicine and Biology 45, 2263, 2000.
7. [Signaloid Developer Documentation](https://docs.signaloid.io)
8. [UxHw API Reference](https://docs.signaloid.io/docs/uxhw-api/)

## License

See [LICENSE](LICENSE).
