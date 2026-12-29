# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `MMCFMaxMinSolver` takes the inner `Solver` by `SMSpp_first_available()`
  of the core: the first of the `BlockSolverConfig` that is in the factory,
  or else, with the resolver of the core on (`SMSpp_RESOLVE`), the first
  that it builds

- `dblNewtonAcc`, `dblNewtonSigma`, `intNewtonArchive`, `intNewtonRetry`
  and `intNewtonBisect` of `MMCFMaxMinSolver`, the inexact Newton method of
  `intSearch` 2, all 0 by default (the behaviour before): each step asks
  the inner `Solver` for an accuracy proportional to `dblLevelTol` and to
  the weight of the best certificate, and gives it a cutoff with the margin
  of `dblCutOffGap` of `BundleSolver`, stopping it at a certificate worth
  about `dblNewtonSigma` times the value its model predicts; a certificate
  enters only if it agrees with the dual value of the inner `Solver` up to
  the rounding and the `dblRelAcc` of the inner `Solver` and of those of
  the components, and after a stop at the cutoff its `dblCutOffGap` times
  the distance from the cutoff (`get_rejected_certificates()` counts those
  rejected), the last `intNewtonArchive` ones are kept, start each level
  from the lowest of their roots and freeze a pair if any of them does; a
  level is closed only once some pair of U is frozen, a step with no
  progress being repeated at most `intNewtonRetry` times and followed by
  at most `intNewtonBisect` bisection steps, budgets per level

- `intNewtonClose` and `strFallbackBSC` of `MMCFMaxMinSolver`: a level of
  the Newton method whose budgets are spent fails (0, the default), is
  closed at its lower bound with `compute()` returning `kLowPrecision` (1),
  or is closed by the Linear Program of the linear method given the frozen
  pairs (2), solved by the `Solver` of `strFallbackBSC`;
  `get_level_closings()` tells how each level was closed

- `get_demands()`, `get_level_gaps()` and `max_level()` of
  `MMCFMaxMinSolver`, with which `MMCFMaxMin_test -k` checks that every
  level is routable given the previous ones and within `dblLevelTol` of
  its max-min value

- `intSearch` 2 of `MMCFMaxMinSolver`: each level by the Newton
  (Dinkelbach) method on the demand that the slack copy alone cannot send,
  whose Lagrangian dual of the mutual capacities gives, for any
  multipliers, an upper bound on the level (that of the max concurrent
  flow) and, with the primal solution scaled within the capacities, a lower
  one; the inner `Solver` is registered to the slack copy, e.g., a
  `LagrangianDualSolver` whose components are the uncapacitated min-cost
  flow problems of the commodities, the distances being the potentials of
  its components, and a pair is frozen
  when the bound that the multipliers give on its rate is within
  `dblFreezeTol` of the level (the rule of Nace et al. if the level is
  exact)

- `MMCFMaxMinSolver`, the max-min fair rates of the pairs of an origin and
  a destination of the commodities of an `MMCFBlock` (each with one origin
  or one destination) by the exact sequence of Linear Programs (the linear
  and the binary and linear algorithm of Danna, Mandal and Singh,
  `intSearch`), all of them the same `Block` built once out of the slack
  copy of the `MMCFBlock`, with no Variable of its own so that a
  `LagrangianDualSolver` can decompose it, a pair being frozen by changing
  the bound of its slack arc and the right-hand side of its row, and solved
  by the `CDASolver` of the `BlockSolverConfig` of `strInnerBSC`, whose
  result short of the required accuracy (`kLowPrecision`) is used only if
  its bounds on the value are within `dblLevelTol`, or, with `intScratch`,
  by a new `CDASolver` for each Linear Program, which loads it as it is
  and starts from scratch, as the reference against which the
  re-optimization is measured;
  `tools/ncflow2nc4.py`, which converts the traffic engineering instances
  of NCFlow to the netCDF format of `MMCFBlock`, a commodity per pair or
  (`--by-origin`) per origin

- the bounds x^k_j <= min( u^k_j , ubar_j ) of the flows of each arc in the
  separable formulation of `MMCFNetworkDesignBlock`, implied by its forcing
  and mutual capacity constraints, so that a relaxation that only keeps the
  bounds of the Variable (that of a `BoxSolver`) is bounded, and so are the
  Lipschitz constants of the Lagrangian function of the arc

- the separable formulation of `MMCFNetworkDesignBlock` (`kSeparable`, the
  int 2 of the Configuration of its static Variable): one `AbstractBlock`
  per arc, with its flows, a copy z_j of y_j, the mutual capacity and the
  forcing constraints, and one with the y, the flow conservation and copy
  constraints being in the father, so that a `LagrangianDualSolver` that
  relaxes them solves one small MILP per arc and one over the y

- the budget of `MMCFNetworkDesignBlock`, at most K_A open arcs
  (`set_budget()`, the dimension `Budget` of its netCDF group), in all its
  formulations

- the arc formulation of `MMCFNetworkDesignBlock` (`kArc`, the int 3 of
  the Configuration of its static Variable), whose sub-Block is the
  `MMCFBlock` with one `BinaryKnapsackBlock` per arc holding the flows of the
  arc and its design variable, so that a `LagrangianDualSolver` with
  `intRecursive` relaxing the flow conservation constraints solves one
  knapsack per arc and gives the strong bound of the problem;
  `MMCFBlock::set_knapsack_structure()` sets the structure of an `MMCFBlock`
  from the code of the Block that holds it

### Changed

- `dblFreezeTol` of `MMCFMaxMinSolver` is relative to the largest dual of
  the rows of the pairs not yet frozen, and no longer absolute: these duals
  sum up to 1, and those of an interior point method without crossover (or
  of a Lagrangian `Solver`) are shared among all the pairs at the level,
  so that with thousands of them no dual was above the threshold and one
  pair was frozen per linear program (e.g., 4687 linear programs on
  Interoute of the Topology Zoo rather than about 690); the same rule
  closes a level by the linear program of `intNewtonClose` 2

- `MMCFBlock::get_slack_copy()` adds a hub node z and the arcs v -> z,
  open to the commodities of which v is an origin, and z -> v, open to
  those of which v is a destination, in place of one arc per pair of an
  origin and a destination of each commodity: the copy has 2 K n slack
  flow variables rather than K P (n nodes, K commodities, P pairs), the
  projection on the original arcs being the same, so that the Linear
  Programs of `MMCFMaxMinSolver` (which freezes a pair on its hub arc) and
  the Benders subproblem of `MMCFNetworkDesignBlock` are the same with far
  fewer columns, e.g., 25901 rather than 414697 on Uninett2010 of NCFlow

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- the Doxygen of `MMCFBlock` gives the MMCF model and its flow and knapsack
  structures in LaTeX, with their source, and says how the strong forcing
  constraints are asked for (value 1 of the Configuration of
  `generate_abstract_constraints()`) and what they are in each structure;
  that of `MMCFMaxMinSolver` cites the algorithms of Danna, Mandal and
  Singh, and that of `MMCFNetworkDesignBlock` gives the full reference of
  its separable formulation

### Fixed

- the linear method of `MMCFMaxMinSolver` froze the pairs at the dual
  level, minus the `get_lb()` of the inner `Solver`, which with an inexact
  one is above the level and whose excess summed up from one level to the
  next until a linear program was refused and `compute()` returned
  `kError` (e.g., status 18 with the barrier of Gurobi without crossover on
  the Topology Zoo); it now freezes them at the level that the primal
  solution certifies, its flows divided by their largest ratio to the
  capacities (also the individual ones), as the Newton method does, when
  this differs from the dual level by more than `dblLevelTol` relative
  (a simplex method stays at the dual level); `get_level_gaps()` gives the
  difference, a frozen pair that loses more than `dblLevelTol` of its
  demand makes `compute()` fail, the primal solution of a step ending with
  `kLowPrecision` is read as well, and `get_var_solution()` gives the
  flows divided by that ratio; an inexact inner `Solver` may still end a
  linear program with `kLowPrecision` and bounds too far apart, which
  makes `compute()` fail as before

- a linear program of the linear method of `MMCFMaxMinSolver` that is not
  accepted, or in whose primal solution a frozen pair loses more than
  `dblLevelTol` of its demand, made `compute()` return `kError` (e.g., the
  barrier of Gurobi without crossover on Interoute and Deltacom of the
  Topology Zoo); it is now solved again by the `Solver` of
  `strFallbackBSC`, if there is one, which freezes the pairs by its duals,
  the rates of the frozen pairs lowered by `dblLevelTol` if they are not
  routable, in which case `compute()` returns `kLowPrecision`; without
  `strFallbackBSC` it fails as before

- `MMCFNetworkDesignBlock` in `kSeparable` and the linear programs of
  `MMCFMaxMinSolver` tell each `AbstractBlock` to delete the containers of
  the `Variable` and `Constraint` given to it, which an `AbstractBlock`
  does not do with one it has not been told how to dispose of, and which
  were leaked

- `MMCFMaxMinSolver::compute()` `read_lock()`s the `MMCFBlock` for the
  whole call by a `BlockLock`, unless its identity owns it already (as
  lent to it), as `Block.h` asks of a `Solver` that reads its `Block`, and
  returns `kBlockLocked` if it cannot be locked; the linear programs are
  solved on copies of their own, which the lock does not reach

- the Newton method of `MMCFMaxMinSolver` (`intSearch` 2) failed a level
  whose bounds met at a certificate of a step above `t_hi`, which froze no
  pair: it now does once the step at `t_hi` that Newton would do next

- `MMCFMaxMinSolver` keeps in view all the `set_par()` and `get_*_par()` of
  its base, by index and by name, which those it redefines hid when it is
  the static type of the call (e.g., `set_par( "intMaxIter" , 5 )` did not
  compile)

- the Doxygen of `MMCFBlock` says that the knapsack structure has one
  `BinaryKnapsackBlock` per arc, not per commodity, and that its flows are
  scaled by the individual capacities u^k_ij, not by the mutual ones

- the exceptions of `MMCFBlock` say the method that throws them, as
  `MMCFBlock::load: can't open file <file>.nod`, in which the name of the
  file was glued to the message

- `MMCFNetworkDesignBlock::separate_Benders_cut()` adds no cut when the
  Solver of the hidden copy has no dual solution, rather than reading the
  duals without asking `has_dual_solution()`, which a `:MILPSolver` that has
  none now refuses by throwing

## [0.7.0] - 2026-11-16


### Fixed

- the installed module `smspp.mmcfblock` could not be imported, since its
  package gave the interface of the module the target of the library by its
  name in the build tree, which an installed package does not have

## [0.6.0] - 2026-11-03

### Added

- the makefiles build the C++20 module `smspp.mmcfblock` when `SMSppMOD` is
  not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or later [see
  `lib/makefile-mod` of SMS++]

- the C++20 module `smspp.mmcfblock` (`src/MMCFBlock.cppm`), which exports
  every name that the headers declare at namespace scope and re-exports
  `smspp.binaryknapsackblock` and `smspp.mcfblock`, so that a source file
  can write `import smspp.mmcfblock;` in place of the `#include` of the
  headers; it is built with the CMake option `SMSpp_BUILD_MODULE`, as the
  target `SMS++::MMCFBlock_module`

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

### Removed

- the form of `chg_demands()` taking an iterator, and its registration in
  the methods factory: the span form checks its length against the Range,
  throwing `std::invalid_argument` if it is shorter

### Fixed

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- `makefile` compiles with the -I of MCFBlock and BinaryKnapsackBlock,
  which it takes in input as the other basic makefiles do: it relied on
  `makefile-s` adding them to `MMCFINC` afterwards, so that whoever
  included it with MCFBlock and BinaryKnapsackBlock already there (e.g.,
  next to CapacitatedFacilityLocationBlock) did not compile

## [0.5.0] - 2026-10-09

### Added

- `MMCFNetworkDesignBlock`, the multicommodity network design problem on an
  `MMCFBlock`, either monolithic (the `MMCFBlock` as a sub-Block with binary
  design variables) or in Benders form (the design variables, the value
  variable and its cuts, the flows being a sub-Block solved by the Solver of
  its `BlockSolverConfig`, from which the Benders cut of a design is
  computed by weak duality)

- `MMCFBlock::set_design_variables()`, which makes the mutual capacity
  constraints read `sum_k x^k_j <= u_j y_j` with the given variables (and,
  if asked, the forcing constraints `x^k_j <= u^k_j y_j`, `u^k_j` being the
  smallest among the individual capacity, `u_j` and the demand of `k`), and
  the getters of the data (`get_C()`, `get_U()`, `get_UTot()`, `get_B()`,
  `get_F()`, `get_Startn()`, `get_Endn()`), of the capacity of a design and
  of the copy of the Block with the capacities scaled

- `chg_demands()`, registered in the method factory so that a `DataMapping`
  can call it, which changes the demand of a range of commodities by
  scaling their node deficits, the flow conservation constraints or the
  deficits of the `MCFBlock` of the commodity following, and `get_demand()`,
  the demand of a commodity; with them a `TwoStageStochasticBlock` can make
  the demands uncertain

- the Block has an `FRealObjective` of its own, with no Variable, besides
  those of its sub-Block, and gives a `ColVariableSolution` as its
  `Solution`, so that it can be the Block of a `LagBFunction`, e.g., as the
  scenario of a `TwoStageStochasticBlock` decomposed by a
  `LagrangianDualSolver`

### Changed

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

### Fixed

- `MMCFBlock::deserialize()` on a Block already loaded destroys the old data
  in place instead of through a temporary, checks the number of mutual
  constraints, and keeps it in the member; the common initialization clears
  the vectors before filling them, and the scalar members start at 0

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

## [0.4.0] - 2026-09-12

### Changed

- which structure the MMCFBlock has, i.e., one MCFBlock per commodity or one
  BinaryKnapsackBlock per arc, is now decided by `set_structure()`, since a
  MMCF instance has no sub-Block of its own and the tree is entirely a
  modelling choice; `generate_abstract_variables()` still makes the choice out
  of the Configuration of the Variable if nobody has made it before, and
  throws if the two disagree

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

## [0.3.1] - 2024-02-28

### Added

- `set_dual()` and `set_potential()` functions

### Changed

- adapted to new CMake / makefile organisation

### Fixed

- bunch of minor fixes

## [0.3.0] - 2022-06-29

### Added

- `serialize()` and `deserialize()` functions

- `get_flow()` and `get_potential()` functions

## [0.2.0] - 2021-12-07

### Added

- Lagrangian Knapsack Relaxation

- possibility of Strong Forcing Constraint in the Knapsack Relaxation

- functions to get flow

### Fixed

- several fixes

## [0.1.0] - 2021-02-05

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/mmcfblock/-/compare/0.7.0...develop
[0.7.0]: https://gitlab.com/smspp/mmcfblock/-/compare/0.6.0...0.7.0
[0.6.0]: https://gitlab.com/smspp/mmcfblock/-/compare/0.5.0...0.6.0
[0.5.0]: https://gitlab.com/smspp/mmcfblock/-/compare/0.4.0...0.5.0
[0.4.0]: https://gitlab.com/smspp/mmcfblock/-/compare/0.3.1...0.4.0
[0.3.1]: https://gitlab.com/smspp/mmcfblock/-/compare/0.3.0...0.3.1
[0.3.0]: https://gitlab.com/smspp/mmcfblock/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/mmcfblock/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/mmcfblock/-/tags/0.1.0
