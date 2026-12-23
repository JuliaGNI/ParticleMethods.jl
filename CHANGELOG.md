# Release Notes

All notable changes to ParticleMethods.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually
changed, so that a compat-only bump can be told apart from a rename or a change in results.

This file was started on 2026-08-31. 4 versions were
released before it, the most recent `v0.1.2`, and none of them are written up here: the
record of that history is `git log` and the tags. It is named as a gap rather than
reconstructed, because a changelog assembled after the fact loses exactly the reasoning that
makes it worth keeping.

## [Unreleased]

### Internal

- **Allocation tests take the minimum of five warm readings through `min_allocated`.**
  `test/helpers/allocations.jl` replaces the single-reading `allocations` barriers with
  `min_allocated(f, args...; kw...)` (default 5 warm readings after one warm-up call, and
  `min_allocated(n::Int, f, args...; kw...)`), so a stray runtime allocation on one reading no
  longer causes a spurious failure. All 57 existing allocation assertions in `test/particle.jl` (9)
  and `test/particle_list.jl` (48) now call `min_allocated` while keeping their `_allocating`
  positive controls and `code_coverage == 0` guards, and `test/particle.jl` adds tests exercising
  `min_allocated` directly.
- **ExplicitImports.jl 1.15 added as a test dependency.** `test/quality/explicit_imports.jl` runs
  `test_explicit_imports(ParticleMethods)` in the `core` test group, checking explicit imports and
  qualified accesses while ignoring the non-public `HDF5` imports (`Dataset`, `Group`,
  `H5DataStore`, `set_extent_dims`) and `Base` qualified accesses (`EltypeUnknown`, `unalias`).

## [0.3.0] — 2026-12-17

### New Features

- **`ParticleList` holds per-particle parameters**: a quantity of each particle that does not
  change in time, such as a constant weight, stored once beside the matrix instead of as a row of
  it. The keyword `particle_parameters` of `ParticleList(list; …)`, which
  `ParticleList(DT, np, nd; …)` and `ParticleList(x, v, w; …)` pass on, maps each name to an array
  indexed from 1 whose last axis has length `np`. Another value, or a name that repeats a
  variable, a parameter or a field name, throws an `ArgumentError`. The list stores the array
  itself, not a copy, with its own element type. `pl.w` is the array, and `pl[i].w` is the view
  `selectdim(pl.w, ndims(pl.w), i)`, so a `1 × np` weight gives each particle a vector of length
  one, as a variable `w = k:k` does. `pl[i]` still allocates nothing. `==` compares the
  per-particle parameters. `pl[i] = p` copies the state of `p` and also the value of each
  per-particle parameter of the list that `p` carries into the slice of particle `i`, so a reorder
  by assignment keeps each value with its particle; a scalar fills a zero-dimensional slice, and
  the list-wide parameters of `p` are not copied. A particle that lacks one of the per-particle
  parameters throws an `ArgumentError`, and a value of another size than the slice a
  `DimensionMismatch`, both before anything is copied. The value assigned is the value before the
  assignment: a value of `p` that shares memory with column `i` of the list, or with the slice of
  another per-particle parameter, is copied first, so no write changes a value that is read after
  it. The assignment allocates nothing when no memory is shared.
  `ParticleList(x, v, w)` still makes `w` a variable. The per-particle parameters are the field
  `pparams`, whose name no variable or parameter may take.
- **`chargeweights` reads a weight `w` that is a variable of one row, or a per-particle parameter
  that is a vector or a `1 × np` matrix.** The element type of the result promotes the element
  types of the list and of `w`, and a per-particle parameter `w` of another shape throws an
  `ArgumentError`.
- **`h5save` writes the per-particle parameters** as the datasets of a group
  `particle_parameters` beside `parameters`, and `ParticleList(h5, path)` reads them back with
  their sizes and element types. A group without it, as in a file of version 0.2.0, reads as a
  list without per-particle parameters. The group is one of the objects that make a group hold a
  list, so a save into a group that holds only `particle_parameters` throws an `ArgumentError`
  unless it passes `overwrite = true`.
- **`ParticleTrajectory` stores a particle list time step by time step** in one group of an HDF5
  file. `ParticleTrajectory(h5, pl, t₀, nsteps; path, chunk, flush)` writes the variables,
  parameters, per-particle parameters and species of `pl` once, as `h5save` writes them, and
  creates the dataset `particles` of size `(nd, np, nsteps)` and the dataset `t` of the type of
  `t₀`, both unlimited along the last axis; it writes `pl.list` and `t₀` as step 1. The attribute
  `nstored` counts the steps written: `push!(traj, pl, t)` and `push!(traj, state, t)` write the
  next slice and its time, then the counter, then flush the file, and grow both datasets by one
  step when they are full. `push!` converts the state matrix to the element type of the trajectory
  before anything is written, so a `Matrix{Any}` of numbers is stored, and a matrix that does not
  convert throws the error of `convert` before the datasets grow; a matrix of another size throws a
  `DimensionMismatch`. A step is committed only by the counter: the slices after `nstored` are not
  part of the trajectory, and no committed step is written again. An HDF5 I/O failure while a step
  is written can still leave the datasets larger than `nstored` steps, and the next `push!` then
  overwrites the uncommitted slice. `length(traj)` is the counter, `timesteps(traj)` the times,
  `traj[k]` step `k` as a new `ParticleList`, and `traj[r]` the matrices of a unit range as one
  array. `ParticleTrajectory(h5; path)` and `h5load(ParticleTrajectory, h5; path)` open a
  trajectory again, to read it or to continue it after a restart. A reopened trajectory takes the
  time type that HDF5 reads, so a trajectory of `String` times takes new steps after a restart.
  `h5load(ParticleTrajectory, fpath)` with a file path throws an `ArgumentError`, because the
  file-path form closes the file before it returns; open the file and pass the handle. The
  constructor throws an `ArgumentError` for `nsteps < 1`, for a group that holds a list or a
  trajectory or has the attribute `nstored`, and for an element type or a time type that HDF5
  does not write and read back as itself. It takes the signed and unsigned integers of 8 to 64
  bits, `Float32`, `Float64` and their complex types, as element type and as time type, `Bool` as
  element type only, and `String` times. A trajectory of `Bool` reads every step back as a
  `Matrix{Bool}`. It refuses a `Bool` time, because a time axis of two values has no use, and
  `Complex{Bool}` for both types. It refuses, among others, `Float16`, `Int128`, `BigFloat`, a
  `SubString` time, which reads back as a `String`, a struct type such as `Rational{Int}`,
  which reads back as named tuples, and a union of the accepted types, such as
  `Union{Int32, Float64}` or `Complex{Union{Int32, Float64}}`, or `Union{}`, which only an empty
  list can have as element type. The constructor throws each of these errors before anything is
  written. A list of a complex element type holds no particles, because every particle has a
  species and a `Species` needs a positive mass, which no complex number is, so such a trajectory
  stores a list with `np = 0`. `ParticleList(h5, path)` throws an `ArgumentError` for a group that
  holds a trajectory, and so does `h5save`, also with `overwrite = true`, before it writes or
  deletes anything: the replacement would delete the list objects of a trajectory and keep its
  counter, and the next `push!` on the open trajectory would lose its step without an error.

### Breaking Changes

- **`ParticleList` builds each `Particle` on demand and no longer stores a vector of them**
  (K3). `pl[i]` and iteration return a particle on a view of column `i`, as before, but the
  field `particles` and its type parameter are gone, so `pl.particles` throws, and
  `eachparticle(pl)` returns a lazy iterator; `collect(eachparticle(pl))` gives the vector. The
  field-wise constructor takes no argument `particles`. A variable or parameter may
  now be named `particles`, but not `state`, the field name of a `Particle`. For
  `ParticleList(rand(7, 10^6); variables = (x = 1:3, v = 4:6, z = 1:6, w = 7),
  parameters = (a = 1, b = 1.0))`, measured on commit `fff0a17` and on this release with one
  script, minimum of five runs:

  | | `fff0a17` | this release |
  |:--|--:|--:|
  | `Base.summarysize(pl)` | 289.9 MiB | 53.4 MiB |
  | construction, allocated | 236.5 MiB | 0.001 MiB |
  | construction, time | 7.5 ms | 0.063 ms |
  | `for p in pl; s += p.x[1]; end` | 15.5 ms | 0.53 ms |
  | `pl1 == pl2` | 76.8 ms | 1.8 ms |

  The 53.4 MiB are the matrix `rand(7, 10^6)` itself, and the last column includes the change to
  the species index below. No dependent read the stored vector: VlasovMethods uses `pl.list` and
  the variable views.
- **The default species index of `ParticleList` is a read-only range that takes no memory per
  particle.** It is the vector of ones `StepRangeLen(1, 0, np)` instead of `ones(Int, np)`, so it
  no longer adds 8 bytes per particle, and a write to it throws, as no other index is valid with
  one species. Construction with the default index allocates 160 bytes at 1000, 2000 and 4000
  particles. The type of the index is a new type parameter of `ParticleList`, and
  `pl.speciesindex` of a list without an explicit index is no longer a `Vector{Int}`. The list
  still copies what the caller passes, as before: the species table is converted to the element
  type of `list`, which gives a new vector, and an explicit index is copied (`copy` for an
  `AbstractVector{Int}`, where a range stays an immutable range, `collect(Int, …)` for any other
  index), so a later write to the caller's vectors does not change the list. An explicit index
  costs 8 bytes per particle, 8480, 16672 and 33056 bytes at the three sizes. The accessors
  `charge`, `mass`, `species` and `chargeweights` run as fast as before.
- **`ParticleList` has a new last type parameter and a new eighth constructor argument for the
  per-particle parameters.** The field-wise constructor takes them after `speciesindex`, and
  their type is the last type parameter of `ParticleList`, after that of the species index, so
  code that calls the field-wise constructor or writes out the type parameters must change. The
  keyword constructors need no change: `particle_parameters` defaults to none.
- **`chargeweights` throws a different message for a list without `w`, and `ChargeWeights` has
  another field.** The `ArgumentError` says
  `the ParticleList has no variable or per-particle parameter w`, where it said
  `no variable w`, so code that matches the message must change. `ChargeWeights` holds the
  vector of weights in the field `weights`, in place of the row `row` of the variable, and has a
  new last type parameter for its type.
- **`h5save` and `h5load` are methods of GeometricBase's generics**, so one function saves and
  loads every type of the packages that build on GeometricBase. ParticleMethods depends on
  GeometricBase 0.15 and no longer defines functions of these names; `ParticleMethods.h5save` is
  `GeometricBase.h5save`, and the same holds for `h5load`. GeometricBase's HDF5 extension adds the
  file-path forms: `h5save(fpath, pl; mode = "w", path = "/")` opens the file and saves the list,
  and `h5load(ParticleList, fpath; path = "/")` reads it. The default `mode = "w"` truncates an
  existing file, so every object in it is removed before the list is saved.
- **A second `h5save` into a group that holds a list throws an `ArgumentError` unless it passes
  `overwrite = true`**, so a save does not replace a list unintentionally. The group holds a list
  when it holds one or more of the objects `particles`, `variables`, `parameters`,
  `particle_parameters` and `species`; the check runs before anything is written or deleted, so
  a refused save leaves the file as it was. A group that holds other objects only takes a list
  without the keyword. With
  `overwrite = true` the save replaces the list as the bug fix of K4 below describes. `overwrite`
  takes a `Bool` only. This holds for `h5save(h5, pl)` on an open file or group, and for the
  file-path form with `mode = "cw"` or `mode = "r+"`, which open an existing file without
  truncating it; `"cw"` also creates a missing file. With the default `mode = "w"` the file-path
  form truncates the file first, so it finds no list and replaces the file without an error.
- **Indexing a `ParticleList` takes one integer or two indices.** `pl[i]` takes an integer only,
  `pl[i] = p` takes a `Particle` only, and `pl[i, j]` and `pl[i, j] = X` index `pl.list`. A single
  index of another type, such as `pl[2:3]`, throws a `MethodError`, as Changed below says, and so
  does an index with three or more components, and `pl[i] = x` with a value that is not a
  `Particle`. The stacking constructor `ParticleList(x, v, w)` takes vectors and matrices, not
  arrays of three or more dimensions.

### Bug Fixes

- **`pl[i] = p` copies the state of the particle `p` into column `i` of the list.** It replaced the
  element `i` of the particle vector instead, so `pl.list` kept the old column while `pl[i]` read
  the state of `p`, which could be a column of another list; a particle whose state is not a
  column view threw a `MethodError`. `pl[i] = p` now returns `pl`, and throws a
  `DimensionMismatch` for a particle with another number of components, checked first.
  It also checks the layout of `p`, which must have the same variable names, each at the same
  indices of its state; another layout throws an `ArgumentError`, because the components would be
  written into the column with another meaning (`pl.x` would read what `p` holds as `v`). The names
  are compared in name order and the indices by the elements they select, so `[4, 5, 6]` and `4:6`
  match and the order in which the names are given does not matter. The list-wide parameters of `p`
  are not copied; its per-particle parameters are, as the New Features item says. The assignment
  allocates nothing when no memory is shared, as for a particle of another list and for one on a
  plain vector.
- **`h5save` throws an `ArgumentError` for a variable index that is not an integer, a unit range
  or a vector of consecutive integers**, before it writes anything. It wrote the first and the
  last index only, so a variable `x = 1:2:5` or `x = [1, 4]` read back as `1:5` or `1:4`, a
  different variable with no error. A vector of consecutive integers such as `x = [1, 2, 3]` is
  still written, as its first and last index, and reads back as the unit range `1:3`; the list
  read back is `==` the original.
- **`h5save` checks every name and every parameter value before it creates or deletes anything.**
  The name of a variable, a parameter or a per-particle parameter that is empty, `.` or contains
  `/` throws `ArgumentError: h5save cannot write the name "<name>" as one HDF5 link; …`. It was
  written at another path, a leading `/` at the file root, and read back as a different list, or
  the save failed partway. A list-wide or per-particle parameter whose element type has no HDF5
  datatype, such as `Any`, `Symbol`, `Vector{Float64}` or `Union{Missing, Float64}`, throws the
  error of HDF5's `datatype`. It threw after the variables and part of the parameters were
  written, and with `overwrite = true` the list saved before was already deleted, so the group
  held neither list. A refused save now leaves the group as it was.
  A list-wide or per-particle parameter whose element type HDF5 stores as a compound type, such as
  `Rational{Int}`, a tuple, a named tuple or `Complex{Rational{Int}}`, throws
  `ArgumentError: h5save cannot write the <parameter|per-particle parameter> <name> of element
  type <T>, which HDF5 stores as a compound type that reads back as named tuples`, before anything
  is written. An array of such elements was written and read back as named tuples, so the list
  read back was not `==` the list saved, and a scalar of such a type threw partway, after
  `variables` and part of `parameters` were written. A complex element type whose real type is an
  HDF5 number type, such as `ComplexF64`, `ComplexF32` or `Complex{Bool}`, is written and reads
  back as itself.
- **`h5save` writes a list-wide parameter that is a strided view, a lazy transpose, a range or a
  `BitArray`** (K6). HDF5 writes only arrays with the strides of an `Array`, so the save threw
  after it had written part of the group. It now writes such a parameter as `convert(Array, …)`,
  as it already wrote the per-particle parameters, and the parameter reads back as an `Array`, a
  `BitVector` as a `Vector{Bool}`. The constructor of `ParticleTrajectory` writes its parameters
  the same way.
- **`h5save` writes a list of `Bool`, and a list stored as a `BitMatrix`** (K10). It wrote the
  groups `parameters`, `particle_parameters`, `species` and `variables` and then threw
  `MethodError: no method matching strides(::BitVector)`, because HDF5 writes only arrays with the
  strides of an `Array`. Two writes broke this: the charges and masses of the species, which a
  broadcast turns into a `BitVector` for a list of `Bool`, and the list itself, when it is a
  `BitMatrix`, as in `ParticleList(trues(2, 3); …)`. The charges and masses are now built with
  `map`, and the list is written as `convert(Array, pl.list)`, so it reads back as a
  `Matrix{Bool}`. The constructor of `ParticleTrajectory` writes its species the same way, which
  is why it takes `Bool` as an element type.
- **A list with parameters out of name order survives the HDF5 round trip.** HDF5 returns the
  parameters in name order, so `ParticleList(f) == pl` was `false` for `parameters = (b = 1, a = 2)`.
  The list now stores its parameters in name order, as it already stored its variables.
- **Every integer type indexes a particle.** `pl[Int32(2)]` returned the matrix element
  `pl.list[2]`, not the particle `pl[2]`.
- **A second `h5save` with `overwrite = true` into one group replaces the list there** (K4). It
  threw an `ErrorException` from HDF5, because a dataset of the first list already existed. With
  `overwrite = true`, `h5save` deletes the objects `particles`, `variables`, `parameters`,
  `particle_parameters` and `species` of the group before it writes, so a list with other
  variables or another size replaces the first one; any other object of the group is kept, except
  in the file-path form with the default `mode = "w"`, which truncates the file first. The old
  list is deleted first, so a write that fails partway leaves the group with neither list, and
  repeated saves can make the file larger; the docstring says both.
- **`chargeweights` throws its own `ArgumentError` when `w` spans more than one row**, as its
  docstring says. The error came from `only`, with a message that named no variable.

### Changed

- **A single index other than an integer throws a `MethodError`**, and two indices index `pl.list`.
  `pl[2:3]` and `pl[2:3] = v` indexed `pl.list` linearly, while `pl[2]` is a particle.
- **A variable or parameter name that repeats another name or a field name throws an
  `ArgumentError`**, from `Particle` and from `ParticleList`. It was an `@assert`, which a
  build may disable.
- **The keyword constructors of `ParticleList` infer their return type.** The variables were sorted
  by name at run time, so `ParticleList(z; variables = …)`, `ParticleList(DT, np, nd; …)` and
  `ParticleList(x, v, w)` inferred a `UnionAll`. The order now comes from the type of the
  `NamedTuple`.
- **`==` on two lists compares `list`, `indices`, `params`, `pparams`, `species` and
  `speciesindex`**, the fields that determine the others, instead of every particle and view as
  well; the table above gives the time.
- **`ParticleMethods` imports the HDF5 names it uses** instead of all names that HDF5
  exports.
- **`propertynames` of a `Particle` and of a `ParticleList` lists the variables and the
  parameters**, then the fields. It listed the fields only, although every variable and parameter
  is a property.
- **`h5save` and `h5load` have docstrings**, and the `ParticleList` docstring says how the stacking
  constructor reads a vector: as a row of particles when `x`, `v` and `w` are all vectors, and as
  the column of a single particle beside matrices.
- **K1 is closed as a decision:** `ChargeWeights` and `chargeweights` stay, for the deposit that
  weights each particle by the charge of its species.
- **A file written by ParticleMethods 0.2.0 loads unchanged.** The test fixture
  `test/fixtures/particle_list_v0.2.0.h5` was written by the `h5save` of tag `v0.2.0`, and
  `test/fixtures/README.md` gives its list and the commands that wrote it.

The tests of `pl[i] = p`, of the single index, of the name check, of the constructor inference and
of the HDF5 round trip of parameters and of variable indices, in `test/integration/defects.jl`,
fail on `fff0a17`. The test of K4 fails there too, but with a `MethodError` for the keyword
`overwrite`, which `fff0a17` does not have, and not with the `ErrorException` of K4. A second save
without the keyword throws an `ArgumentError` by design, so the test cannot reproduce K4's own
symptom. The allocation tests of `pl[i]` and of a loop over the particles, in
`test/particle_list.jl`, guard the name check, which allocates 64 bytes on every `pl[i]` when it
does not specialise on the type.

## [0.2.0] — 2026-11-14

### New Features

- **`scripts/particle_list_profile.jl` is under version control**, and lives in `scripts/` rather
  than `test/`. It builds a `ParticleList` of 10⁶ particles with six components and profiles an
  in-place update over `pl.x` and `pl.v` under `--track-allocation`. It measures rather than
  asserts, so `test/` was the wrong home: a profiling harness that runs as part of the suite costs
  a minute and checks nothing.
- **`ParticleList` carries a species table and a per-particle species index.** A new `Species`
  type holds a name, a charge and a mass, and rejects a mass that is not positive (`NaN`
  included). `charge(pl, i)`, `mass(pl, i)` and `species(pl, i)`
  read them back for each particle, and `chargeweights(pl)` returns the charge-weighted weights
  `q_i · w_i` as a lazy `1 × np` matrix, the weight a charge deposit reads. A list built without
  a species holds one species with charge and mass one, so `q · w` is `w` and every existing
  result is unchanged. `h5save` writes the species table and the index as a group beside
  `particles`, and a file without that group loads with the default species. The species index
  costs 8 bytes per particle at construction.

### Changed

- **`test/defects.jl` moved to `test/integration/defects.jl`.** It tests `src/particle.jl`,
  `src/particle_list.jl` and `src/hdf5_utils.jl`, whose deepest common directory is `src/`
  itself. The test convention keeps a test file at the top level of `test/` only where it
  mirrors `src/<name>.jl`, so a test that spans several top-level source files goes under
  `test/integration/`. `test/runtests.jl` includes it from there, with the same label and group.
- **CI uploads coverage from the `Julia 1 - ubuntu-latest` job** instead of `Julia min`, and a
  test job saves the Julia cache only when it succeeds.
- **`test/Project.toml` no longer carries a `[compat]` entry for `HDF5`** (`"0.16, 0.17"`).
  `HDF5` is a dependency of the root `Project.toml`, whose `[compat]` bound governs the test
  environment too. A test or docs project keeps `[compat]` entries only for its own test-only or
  docs-only dependencies, because a copy of a root bound can only duplicate or narrow it, and a
  duplicate drifts.
- **Test floors raised for the CI downgrade check on Julia 1.12** (`test/Project.toml`).
  `StaticArrays` goes from `1` to `1.5.17`: every release before 1.5.17 caps Julia at 1.10, so
  the resolve cannot reach the old floor. `Aqua` goes from `0.8` to `0.8.14`: Aqua 0.8.0 to 0.8.13
  read `TypeName.mt` in the piracy check, a field Julia 1.12 removed, and 0.8.14 is the first
  release that examines `Core.methodtable` instead. The suite passes at these floors.
- **`makeclean.sh` is tracked.** The same script is tracked in the other ten repositories that
  carry it, and this copy is byte-identical to them; this package was the only one where it had
  never been added.
- **`.gitignore` now covers `*.h5` and `*.hdf5`.** The suite writes `temp.h5`
  (`test/particle_list_tests.jl:81`) and never removes it, so it sat untracked and visible in
  every `git status`. `VlasovMethods` already ignored both patterns.
- **`ParticleList` constructor from matrix now builds variable views lazily.** Previously
  it eagerly materialized, for every declared variable, a `Vector` of one `SubArray` view
  per particle — a redundant representation of the underlying matrix. It now uses
  `eachslice` over each variable's view, yielding a zero-allocation `AbstractVector` with
  the same element type and values. Measured at `np = 10⁶` particles, `nd = 6`
  components, three variables: allocation reduced from 328.0 MB to 184.0 MB (43.9%
  reduction). The species index, which the constructor builds as well, adds 8 bytes per
  particle on top of that; see the species entry under New Features.
- **`StaticArrays` removed from `[deps]` in Project.toml.** The `using StaticArrays: MVector` import
  in `src/ParticleMethods.jl` was the only use in `src/` and was removed by the `Particle(DT, len)`
  change. It is a test-only dependency in `test/Project.toml`, because the test suite uses it.
  `Aqua.test_stale_deps` now passes on this package.
- **`Base.iterate(pl::ParticleList, state)` forwards to `pl.particles`.** One method covers the
  first and the later steps, and the state is the state of `iterate` over the particle vector:
  the index of the next particle, not of the last one.
- **Aqua.jl 0.8 added as a test dependency.** `Aqua.test_all(ParticleMethods)` runs inside
  its own `@testset "Aqua"` in `test/runtests.jl`, so a failing check fails the suite. All
  11 checks pass with Aqua 0.8.18, among them undefined exports, piracy, ambiguities and
  stale dependencies.
- **Docstrings written for the module, `Particle` and `ParticleList`.** These were the only
  exported names without one (`eachparticle` had one).
  `Base.Docs.undocumented_names(ParticleMethods)` is now empty, and the library page renders
  all four.
- **The test suite follows the shared test convention.** The test files mirror `src/`:
  `test/particle.jl`, `test/particle_list.jl`, `test/species.jl`, and
  `test/integration/defects.jl`, which spans several source files. The Aqua checks are in `test/quality/aqua.jl`. `test/runtests.jl` holds one
  `@safetestset` per file in the `core` group, so each file runs in its own module, and
  `Pkg.test(test_args = ["core"])` selects a group; empty `ARGS` runs `core` and `slow`. Each
  file has its own `using` statements and a fixed seed where it draws random numbers. The
  test dependencies are in `test/Project.toml`; `Random` is added, and the tests use
  `SafeTestsets`. The root `Project.toml` has no
  `[extras]`, `[targets]` or test-only compat entries.
- **HDF5 floor raised to 0.16.16** (`[compat]` `"0.16.16, 0.17"`). `h5save` now writes the species
  names as a variable-length string dataset (`species/name`). HDF5.jl 0.16.0 to 0.16.15 cannot read
  a variable-length string on Julia 1.10, because its loader calls `Base._memcpy!`, which Julia 1.10
  does not define; 0.16.16 guards that call.
- **The tests assert that the accessors, the indexing and the iteration infer and allocate
  nothing**, on a `Float32` and a `Float64` list: `getproperty` and `hasproperty` of
  `ParticleList` and of `Particle`, the scalar `getindex` and `setindex!` of `ParticleList` and its
  column `setindex!`, `length`, `size`, `eachindex`, `eltype`, `eachparticle` and `iterate`;
  `length`, `eachindex` and `iterate` on an empty list too. No source file changes. The barrier
  `allocations` moves to `test/helpers/allocations.jl`, which `test/particle.jl` and
  `test/particle_list.jl` include. Each allocation assertion, the four existing ones of `charge`,
  `mass`, `species` and `chargeweights` included, has a positive control on the same barrier and is
  skipped in a run with code coverage.

### Bug Fixes

- **`Base.hasproperty(::ParticleList, s)` now checks the correct struct.** Previously it fell through
  to `hasfield(Particle, s)` instead of `hasfield(ParticleList, s)`, so `hasproperty(pl, :list)` and
  other `ParticleList`-only field names incorrectly returned `false`.
- **`Base.iterate(pl::ParticleList)` terminates correctly.** Previously it returned `(pl[1], 1)`
  unconditionally, so iterating an empty `ParticleList` threw `BoundsError` instead of returning
  `nothing`.
- **`collect(pl::ParticleList)` returns the particles.** It threw a `MethodError`, because
  `eltype` gives the numeric element type but iteration yields `Particle`s. `ParticleList` now
  declares `Base.IteratorEltype` as `EltypeUnknown()`, and `eltype` still gives the numeric type.
- **`eachparticle` is now defined.** It was exported from the module but never defined, so calling it
  threw `UndefVarError`. It is defined as `eachparticle(pl::ParticleList) = pl.particles`.
- **HDF5 round-trip preserves scalar vs. range indices.** Previously `h5save`/`ParticleList(::H5DataStore)`
  converted a scalar variable index (e.g., `w = 7`) to a 1-element `UnitRange` (`7:7`), silently
  changing type and shape. The write path now stores a 1-element array for scalars and 2-element for
  ranges; the read path distinguishes them by length. (An HDF5 file written before this change stores
  `[i, i]` for a scalar index `i`, which reads back as the 1-element range `i:i` since the read path
  uses length only.)

### Breaking Changes

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.10). A breaking change under
  this package's pre-1.0 convention: a caller on Julia 1.10 or 1.11 can no longer install this
  version. Nothing in the package's code changes: it had no version-conditional code and no
  workaround that existed only for the older floor.
- **`Particle(DT, len; kwargs...)` now returns fully inferred state.** The length-based constructor
  previously built state as `MVector{len}(zeros(DT, len))`, using runtime `len::Int` as a type
  parameter and making return type uninferrable. It now builds plain `zeros(DT, len)` (a `Vector`),
  which is fully inferred regardless of runtime length. The `state` field type remains generic
  (`AbstractVector`), but this constructor's concrete return type is now correct. This changes
  equality semantics: `Particle(Float64, 7) == Particle(MVector{7}(zeros(7)))` was `true` before
  and is now `false`, because `==` requires the state types to match.
- **`species` and `speciesindex` are field names of `ParticleList`, so they are reserved.** The
  constructor asserts that variable and parameter names are disjoint from the field names, so a
  variable or parameter named `species` or `speciesindex` now fails with an `AssertionError`. Rename
  such a variable or parameter.
- **The field-wise constructor of `ParticleList` takes eight arguments.** The six-argument
  `ParticleList(list, views, params, particles, variables, indices)` is removed; the species table
  `species` and the per-particle index `speciesindex` follow `indices`. A caller of the six-argument
  form passes both, or builds the list with the keyword constructors, which default to one species.
