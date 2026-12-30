# MMCFBlock

[![Pipeline](https://gitlab.com/smspp/mmcfblock/badges/develop/pipeline.svg)](https://gitlab.com/smspp/mmcfblock/-/pipelines?ref=develop)
[![Release](https://gitlab.com/smspp/mmcfblock/-/badges/release.svg)](https://gitlab.com/smspp/mmcfblock/-/releases)
[![Doxygen](https://img.shields.io/badge/docs-Doxygen-blue)](https://smspp.gitlab.io/smspp-project/)
[![Sphinx](https://img.shields.io/badge/docs-Sphinx-blue)](https://smspp.gitlab.io/smspp-project/sphinx/api/MMCFBlock/index.html)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://smspp.gitlab.io/smspp-project/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/SMSpp-Project/smspp-project/actions/workflows/platforms.yml)

(So far, only a rough sketch of) a `Block` for Multicommodity Min-Cost
Flow (MMCF) and Multicommodity Network Design problems.

The rationale for the class is that MMCF can be read in a variety of
formats and can be represented in a number of different ways. The
`MMCFBlock` so far basically only provides a convenient way to read an
instance out of the many formats, such as some of those available from

    https://commalab.di.unipi.it/datasets/mmcf/

and construct the two most basic formulations, i.e.:

- the standard *flow formulation* in which *k* (number of commodities)
  `MCFBlock` sub-`Block` are constructed, one for each commodity, and
  the linking constraints (mutual capacity, with possibly strong forcing
  constraints in the network design case) are handled in the father
  `MMCFBlock`;

- the standard *knapsack formulation* in which *m* (number of arcs)
  `BinaryKnapsackBlock` sub-`Block` are constructed, one for each arc,
  and the linking constraints (flow conservation ones) are handled in
  the father `MMCFBlock`.

Other formulations will perhaps follow. `MMCFBlock` is still in very early
stages of the development.

The module also has `MMCFMaxMinSolver`, which computes the max-min fair
rates of the pairs of an origin and a destination of the commodities (each
with one origin or one destination) by the exact sequence of Linear Programs
of Danna, Mandal and Singh (INFOCOM 2012), linear or binary and linear,
moving from one to the next by changes of bounds of the same `Block` (a
copy of the `MMCFBlock` whose unserved demand flows through a hub node) and
solving them with any `CDASolver` named by a `BlockSolverConfig`, e.g., a
`:MILPSolver` or a `LagrangianDualSolver` that decomposes them by
commodity (a step that this ends with `kLowPrecision` is used only if
the bounds of the `CDASolver` on its value are within `dblLevelTol`, the
pairs are frozen at the level that its primal solution, scaled within the
capacities, certifies if this is farther than `dblLevelTol` from its value,
a Linear Program that the `CDASolver` does not end so is solved again by the
`Solver` of `strFallbackBSC`, and `intScratch` has each Linear Program
solved by a new `CDASolver`, from scratch, as the reference of the
re-optimization), or, with `intSearch` 2,
by the Newton method on the Lagrangian dual of the capacities of the copy
alone, whose components are uncapacitated min-cost flow problems, with
steps that may be inexact (a cutoff with a margin for the bundle method of
the dual, an archive of the certificates found, a budget of repeated and
bisection steps per level, and the Linear Program of the linear method to
close a level whose budget is spent);
`tools/ncflow2nc4.py` converts the traffic engineering instances
of NCFlow (Topology Zoo topologies and traffic matrices) to the netCDF
format of `MMCFBlock`, with a commodity per pair or, with `--by-origin`,
per origin, which gives the same rates with far fewer flow variables.


## Getting started

These instructions will let you build `MMCFBlock` on your system.

The module also comes ready-made: on Ubuntu as `libsmspp-mmcf-dev` (and
`smspp-mmcf` for the tool), in vcpkg as `smspp[core,mmcf]`, and in the other
channels that the [installation
guide](https://gitlab.com/smspp/smspp-project/-/wikis/Installing-SMS++) of
SMS++ lists. What follows is about building it yourself.

### Requirements

- [SMS++ core library](https://gitlab.com/smspp/smspp)

- [MCFBlock](https://gitlab.com/smspp/mcfblock)

- [BinaryKnapsackBlock](https://gitlab.com/smspp/binaryknapsackblock)

### Build and install with CMake

Configure and build the library with:

```sh
mkdir build
cd build
cmake ..
cmake --build .
```

The library has the same configuration options of
[SMS++](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration).
Optionally, install the library in the system with:

```sh
cmake --install .
```

### Usage with CMake

After the module is built, you can use it in your CMake project with:

```cmake
find_package(MMCFBlock)
target_link_libraries(<my_target> SMS++::MMCFBlock)
```

### Build and install with makefiles

Carefully hand-crafted makefiles have also been developed for those unwilling
to use CMake. Makefiles build the executable in-source (in the same directory
tree where the code is) as opposed to out-of-source (in the copy of the
directory tree constructed in the build/ folder) and therefore it is more
convenient when having to recompile often, such as when developing/debugging
a new module, as opposed to the compile-and-forget usage envisioned by CMake.

Each executable using `MMCFBlock` has to include a "main makefile" of the
module, which typically is either [makefile-c](makefile-c) including all
necessary libraries comprised the "core SMS++" one, or
[makefile-s](makefile-s) including all necessary libraries but not the "core
SMS++" one (for the common case in which this is used together with other
modules that already include them). One relevant case is the
[tester comparing MMCFBlock with the old MMCFClass](https://gitlab.com/smspp/tests/-/tree/develop/MMCFBlock?ref_type=heads).
The makefiles in turn recursively include all the required other makefiles,
hence one should only need to edit the "main makefile" for compilation type
(C++ compiler and its options) and it all should be good to go. In case some
of the external libraries are not at their default location, it should only be
necessary to create the `../extlib/makefile-paths` out of the
`extlib/makefile-default-paths-*` for your OS `*` and edit the relevant bits
(commenting out all the rest).

Check the [SMS++ installation wiki](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration#location-of-external-libraries)
for further details.


## Getting help

If you need support, you want to submit bugs or propose a new feature, you can
[open a new issue](https://gitlab.com/smspp/mmcfblock/-/issues/new).


## Contributing

Please read [CONTRIBUTING.md](CONTRIBUTING.md) for details on our code of
conduct, and the process for submitting merge requests to us.


## Authors

- **Francesca Demelas**  
  Laboratoire d'Informatique de Paris Nord  
  Universite' Sorbonne Paris Nord

- **Enrico Gorgone**  
  Dipartimento di Matematica e Informatica  
  Università di Cagliari

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa

### Contributors

- **Antonio Frangioni**  
  Dipartimento di Informatica  
  Università di Pisa


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html) -
see the [LICENSE](LICENSE) file for details.


## Disclaimer

The code is currently provided free of charge under an open-source license.
As such, it is provided "*as is*", without any explicit or implicit warranty
that it will properly behave or it will suit your needs. The Authors of
the code cannot be considered liable, either directly or indirectly, for
any damage or loss that anybody could suffer for having used it. More
details about the non-warranty attached to this code are available in the
license description file.
