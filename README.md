[![codecov](https://codecov.io/gh/ispg-group/openfms/graph/badge.svg?token=H1IEDF52ZX)](https://codecov.io/gh/ispg-group/openfms)
[![Fortitude](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/PlasmaFAIR/fortitude/main/docs/assets/badge/v0.json)](https://github.com/PlasmaFAIR/fortitude)

# OpenFMS: ab initio multiple spawning code

This is an open-source version of the FMS90 code by Todd Martínez et al

The code is based on the `FMS-TeraChem-Simple` branch, and has been significantly pruned and refactored.
It currently contains the MPI interface to TeraChem and various analytical (toy) potentials.

## OpenFMS manual

The PDF version of the manual for the latest stable version is available to [download here](https://github.com/ispg-group/openfms/releases/download/v0.1.0/OpenFMS_manual.pdf).
The latest version is hosted on [Overleaf](https://www.overleaf.com/read/qjwvpfgdpndf#507ae2).
The LaTeX source text file is also available in this repo at [docs/OpenFMS_manual.tex](docs/OpenFMS_manual.tex),
though it might not be fully up-to-date with the version on OverLeaf.

## Installation

To compile the code and run the test suite, the following sequence should work on a typical unix machine with GCC toolchain intalled.

```console
./configure.sh
make -j
make unittest
make test
```

Note: The `configure.sh` script is very barebones, you might need to tweak the CONFIGFMS file that it generates.

In the default (`toy`) compilation target, only the analytical model potentials are available.

To compile with TeraChem interface, run:

```console
./configure.sh --interface tc
```

In this case, the compiler needs to be changed to `mpif90` using the MPI implementation
that is matching the version that was used to compile TeraChem (typically MPICH or IntelMPI).
To compile MPICH, we recommend using the included `.github/install_mpich.sh` script.
Note that MPICH version >=4.0 is strongly encouraged as earlier versions
contained bugs that were affecting the TeraChem interface.


### Running simulations using TeraChem interface

The current interface with TeraChem utilizes the MPI protocol
to connect the OpenFMS and TeraChem processes. It is crucial that both TeraChem and OpenFMS are compiled
with the same MPI library. Even then, succesfully establishing the connection between the two processes
might be tricky. We highly recommend using the provided `run_fms_tc.sh` script for this purpose.

### CMake support
Currently only the standalone analytical-potential can be compiled and tested with CMake:

```console
# Configure
cmake -S . -B build
# Compile
cmake --build build -j
# Run tests
ctest --test-dir build --output-on-failure
```

## Development

Please see the [Contribution Guide](CONTRIBUTING.md).
