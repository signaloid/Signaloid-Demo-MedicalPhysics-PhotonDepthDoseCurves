# Input files

The demo reads no input file by default. Use the `-i` option to read the beam
energy from a CSV file. The file needs a header `beamEnergyMeV` and one row
with the beam energy in MeV. Monte Carlo mode (`-M`) does not support `-i`.
