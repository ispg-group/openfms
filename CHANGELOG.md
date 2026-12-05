# CHANGELOG

## v0.1.0 - 2026-12-04
This is a first official release of OpenFMS. 🎉 Going forward, we plan to release versions more often, roughly following the [semver semantics](https://semver.org/).

OpenFMS started its life from the top of the `FMS-TeraChem-Simple` branch in the original (closed source) FMS90 repository (commit 2831e0f137dcaba9899c290c9b1ab07173383c63). As the saying goes, we are literally standing on the shoulders of giants, and hope to preserve the rigor of the original code, while allowing for further development of the multiple spawning algorithms in an open source code base.

This first release is focused on a backwards compatibility with the original FMS90 code.
In practice, you should be able to start a simulation with TeraChem backend for electronic structure using a single set of input files (Control.dat, Geometry.dat), and FMS90 and OpenFMS should agree with each other within numerical precision. If that is not the case, please let us know and [submit an issue on GitHub](https://github.com/ispg-group/openfms/issues/new).

This guarantee does not apply to features that have been removed, please see https://github.com/ispg-group/openfms/issues/20 for the list of differences between OpenFMS and FMS90. If we have removed something that you need, please let us know!

Currently, we only support TeraChem as an electronic structure backend, but support for other programs is under development.

Due to various reasons, we chose to start a fresh git repository for OpenFMS. Therefore, the list of changes below is not complete, as the original development of OpenFMS took place in a private repository. If you need to do a git history spelunking, contact us.

### Breaking Changes ⚠️
* Remove dcd trajectory output by @danielhollas in https://github.com/ispg-group/openfms/pull/34
* Rename symlink openfms.e -> openfms by @danielhollas in https://github.com/ispg-group/openfms/pull/24
* Rename `misc_options` file to `tc_options` (reading `misc_options` has been deprecated) by @danielhollas in https://github.com/ispg-group/openfms/pull/26
* See https://github.com/ispg-group/openfms/issues/20 for the complete list of removed features.

### New Features 🌸
* Initial SPA1 Implementation for 1D Model by @adamjharrison in https://github.com/ispg-group/openfms/pull/7
* Separated Stochastic Selection - (initial implementation) by @verab98 in https://github.com/ispg-group/openfms/pull/58
* Reduce CPU usage when waiting for TeraChem by @danielhollas in https://github.com/ispg-group/openfms/pull/22
* Add script for running FMS-TC simulation by @danielhollas in https://github.com/ispg-group/openfms/pull/21
* Pass terachem port name as cmdline argument by @danielhollas in https://github.com/ispg-group/openfms/pull/25
* Add basic cmdline parsing and help output by @danielhollas in https://github.com/ispg-group/openfms/pull/23
* Add detailed build information in FMS.out banner by @eirik-kjonstad in https://github.com/ispg-group/openfms/pull/35
* Add basic CMake support by @eirik-kjonstad in https://github.com/ispg-group/openfms/pull/32
* Added NHC thermostat function by @tingyao-lu in https://github.com/ispg-group/openfms/pull/87
* Optional compilation with fortran-lang stdlib by @danielhollas in https://github.com/ispg-group/openfms/pull/98
* Support aocc and nvfortran compilers by @danielhollas in https://github.com/ispg-group/openfms/pull/44
* Rename the default interface from 'zero' to 'toy' by @danielhollas in https://github.com/ispg-group/openfms/pull/126

### Code cleanup and testing 🧹
* Count number of failed and successful tests by @danielhollas in https://github.com/ispg-group/openfms/pull/69
* Test for SSGAIMS by @verab98 in https://github.com/ispg-group/openfms/pull/60
* Add copy_from subroutine for Particle class by @yoricklassmann in https://github.com/ispg-group/openfms/pull/63
* Replace all trajectory assignments via = with a call to copy_from by @yoricklassmann in https://github.com/ispg-group/openfms/pull/64
* Replace all Bundle assigments via = with a call to copy_from by @yoricklassmann in https://github.com/ispg-group/openfms/pull/65
* Group spawning module parameters into a single derived type by @yoricklassmann in https://github.com/ispg-group/openfms/pull/66
* Clean up ToyModel module by @yoricklassmann in https://github.com/ispg-group/openfms/pull/67
* Cleanup Persico and Izmaylov toy models by @danielhollas in https://github.com/ispg-group/openfms/pull/79
* Add test case for Persico model by @yoricklassmann in https://github.com/ispg-group/openfms/pull/83
* Introduce glModelType enum by @danielhollas in https://github.com/ispg-group/openfms/pull/105
* Specify spawn param defaults in derived type definition by @danielhollas in https://github.com/ispg-group/openfms/pull/109
* First numerical unit test for the overlap module by @yoricklassmann in https://github.com/ispg-group/openfms/pull/53

### Documentation 📝
* Add CONTRIBUTING.md guide by @danielhollas in https://github.com/ispg-group/openfms/pull/19
* First steps towards a useful developer documentation by @yoricklassmann in https://github.com/ispg-group/openfms/pull/42
* Add more details to CONTRIBUTING.md about prek usage  by @danielhollas in https://github.com/ispg-group/openfms/pull/103
* Fix ford warnings by @danielhollas in https://github.com/ispg-group/openfms/pull/56
* Tweak docstrings for autogenerated docs by @danielhollas in https://github.com/ispg-group/openfms/pull/100

### Other Changes 🖇️
* Add fprettify autoformatter, same configuration as in ABIN by @danielhollas in https://github.com/ispg-group/openfms/pull/1
* Use prek to run linter and autoformatter by @danielhollas in https://github.com/ispg-group/openfms/pull/2
* Add .git-blame-ignore-revs file by @danielhollas in https://github.com/ispg-group/openfms/pull/5
* Don't include the main program in libfms.a by @danielhollas in https://github.com/ispg-group/openfms/pull/29
* Install fprettify dependencies automatically with prek by @danielhollas in https://github.com/ispg-group/openfms/pull/37
* Convert .pre-commit-config.yaml to prek.toml by @danielhollas in https://github.com/ispg-group/openfms/pull/38
* Inject BUILD_DATE via compiler flag by @danielhollas in https://github.com/ispg-group/openfms/pull/36
* fortitude: Enable `nonportable-shortcircuit-inquiry` rule by @danielhollas in https://github.com/ispg-group/openfms/pull/45
* fortitude: enable `unchecked-stat` rule by @danielhollas in https://github.com/ispg-group/openfms/pull/46
* fortitude: Autofixes from preview rules by @danielhollas in https://github.com/ispg-group/openfms/pull/47
* Flush selected output files by @eirik-kjonstad in https://github.com/ispg-group/openfms/pull/51
* Modernize a few declarations (real*8, int*4) by @eirik-kjonstad in https://github.com/ispg-group/openfms/pull/52
* Add missing intent attributes by @danielhollas in https://github.com/ispg-group/openfms/pull/55
* Fix Makefile dependency on openfms.f90 by @danielhollas in https://github.com/ispg-group/openfms/pull/57
* Store dimensions (orbital matrix, CI vectors) in Checkpoint.txt by @eirik-kjonstad in https://github.com/ispg-group/openfms/pull/54
* prek: Remove shellcheck, add ruff by @danielhollas in https://github.com/ispg-group/openfms/pull/68
* Better FCTYPE detection by @danielhollas in https://github.com/ispg-group/openfms/pull/70
* Prolong CSSAIMS test by @danielhollas in https://github.com/ispg-group/openfms/pull/72
* Remove Tully model 1 from ToyModule by @danielhollas in https://github.com/ispg-group/openfms/pull/75
* Move GAIMS model into separate subroutine in ToyModule by @danielhollas in https://github.com/ispg-group/openfms/pull/77
* Don't run unit tests with nvfortran by @danielhollas in https://github.com/ispg-group/openfms/pull/78
* Fail CI job if Codecov upload fails by @danielhollas in https://github.com/ispg-group/openfms/pull/81
* Tweak compiler options to improve code coverage precision by @danielhollas in https://github.com/ispg-group/openfms/pull/76
* Remove some unused global variables by @yoricklassmann in https://github.com/ispg-group/openfms/pull/82
* Cleanup comments in remove_dead.F90 by @danielhollas in https://github.com/ispg-group/openfms/pull/84
* Add missing intent attributes to ThermoModule by @danielhollas in https://github.com/ispg-group/openfms/pull/88
* Fixed the missing time column of Dipole.* by @tingyao-lu in https://github.com/ispg-group/openfms/pull/97
* Add AGENTS.md by @danielhollas in https://github.com/ispg-group/openfms/pull/102
* Remove TemplateModule by @danielhollas in https://github.com/ispg-group/openfms/pull/107
* Spawn module tweaks by @danielhollas in https://github.com/ispg-group/openfms/pull/110
* Fix encoding in numdiff by @danielhollas in https://github.com/ispg-group/openfms/pull/113
* Bring back removed keywords for backwards compatibility of Control.dat by @danielhollas in https://github.com/ispg-group/openfms/pull/114
* Group global timers into derived type by @danielhollas in https://github.com/ispg-group/openfms/pull/115
* Only print a warning for deprecated Adaptive keyword by @danielhollas in https://github.com/ispg-group/openfms/pull/116
* Fix restart file compatibility with Fms90 for TC test suite by @danielhollas in https://github.com/ispg-group/openfms/pull/117
* Define OpenFMS version in VERSION file + add its validation by @danielhollas in https://github.com/ispg-group/openfms/pull/119
* Add dependabot and release changelog configurations by @danielhollas in https://github.com/ispg-group/openfms/pull/123

### New Contributors
* @danielhollas made their first contribution in https://github.com/ispg-group/openfms/pull/1
* @adamjharrison made their first contribution in https://github.com/ispg-group/openfms/pull/7
* @claudiamagi made their first contribution in https://github.com/ispg-group/openfms/pull/31
* @eirik-kjonstad made their first contribution in https://github.com/ispg-group/openfms/pull/35
* @yoricklassmann made their first contribution in https://github.com/ispg-group/openfms/pull/42
* @verab98 made their first contribution in https://github.com/ispg-group/openfms/pull/58
* @tingyao-lu made their first contribution in https://github.com/ispg-group/openfms/pull/97
* @imaad-ansari made their first contribution in https://github.com/ispg-group/openfms/pull/98

**Full Changelog**: https://github.com/ispg-group/openfms/commits/v0.1.0
