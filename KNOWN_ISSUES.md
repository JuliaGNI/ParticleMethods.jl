# Known issues

### K2 · `isempty` on an empty `ParticleList` raises `BoundsError` in the released 0.1.2.

- **location:** `src/particle_list.jl:94 (v0.1.2)`
- **evidence:** Release 0.1.2 defines `Base.iterate(pl::ParticleList) = (pl[1], 1)`, which reads
  element 1 before anything checks that the list is empty, and `isempty` falls back to `iterate`.
  Probe on the registered 0.1.2, Julia 1.13: `isempty(ParticleDistribution(1, 1, 0).particles)`
  throws `BoundsError: attempt to access 0-element Vector{Particle{…}} at index [1]`, with the
  stack `getindex @ particle_list.jl:80` → `iterate @ particle_list.jl:94` →
  `isempty @ essentials.jl:1130`. `main` (`b738f80`) replaces the two `iterate` methods with
  `iterate(pl::ParticleList, state...) = iterate(pl.particles, state...)`
  (`src/particle_list.jl:169`), so the same call returns `true` there; the released 0.1.2 still
  carries the defect, and a dependent that works around it cites nothing. VlasovMethods'
  extension checks the length instead and says why at `ext/VlasovMethodsMakieExt.jl:21-22`.
- **kind:** defect
- **found:** PR #20

### K7 · `ParticleList` and `Particle` define `==` without `hash`, so two equal lists hash differently.

- **location:** `src/particle_list.jl` `function Base.:(==)(pl1::ParticleList`
- **evidence:** `src/particle_list.jl` and `src/particle.jl` define `Base.:(==)` and no
  `Base.hash`, so `hash` falls back to object identity. Probe on Julia 1.13 with two lists
  `ParticleList(zeros(2, 2); variables = (x = 1, v = 2))`:

  ```
  == true, hash equal false, Set length 2
  particle == true, hash equal false
  ```

  A `Set` or a `Dict` key therefore treats two equal lists or particles as distinct. The same
  holds on `ac2341f`.
- **kind:** defect
- **found:** 2026-12-14

### K9 · `h5save` writes a list whose element type HDF5 stores as a compound type, and the list does not read back.

- **location:** `src/particle_list.jl` `function _check_fixed(p::ParticleList)`
- **evidence:** `_check_fixed` refuses a compound element type of a parameter, but not of the list
  itself. HDF5 writes a `Rational{Int}` list, and the species charge and mass of that type, as
  compound types, which read back as named tuples. Probe on Julia 1.13, HDF5 0.17.5:
  `h5save(h5, ParticleList(Rational{Int}[1//2 1//3; 1//4 1//5]; variables = (x = 1, v = 2)); path = "/r")`
  succeeds, `eltype(h5["r/particles"])` is `@NamedTuple{num::Int64, den::Int64}`, and
  `ParticleList(h5, "/r")` throws
  `MethodError: no method matching zero(::Type{@NamedTuple{num::Int64, den::Int64}})`.
  `ParticleTrajectory` refuses such an element type before it writes anything; the fix is the same
  refusal in `_check_fixed`, which `h5save` shares.
- **kind:** defect
- **found:** PR #31

### K10 · `h5save` of a list of `Bool` writes four groups and then throws.

- **location:** `src/particle_list.jl` `sgroup["charge"] = charge.(p.species)`
- **evidence:** The species of a `Bool` list have `Bool` charges and masses, and `charge.(p.species)`
  is a `BitVector`, which HDF5 cannot write. Probe on Julia 1.13, HDF5 0.17.5:
  `h5save(file, ParticleList(fill(true, 2, 3); variables = (x = 1, v = 2)); path = "/b")` throws
  `MethodError: no method matching strides(::BitVector)`, and the group `b` then holds
  `["parameters", "particle_parameters", "species", "variables"]`. `ParticleTrajectory` refuses the
  element type `Bool` before it writes anything.
- **kind:** defect
- **found:** 2026-12-17

### K11 · A test of `h5save` matches the text of HDF5's `MethodError`, which Julia 1.14 prints differently.

- **location:** `test/particle_list.jl` `nodatatype = r"^MethodError: no method matching hdf5_type_id`
- **evidence:** The pattern expects `hdf5_type_id(::Type{Any}, ::Val{false})`. Julia 1.14.0-beta2
  with HDF5 0.17.5 prints `hdf5_type_id(::Core.TypeEgal{Any}, ::Val{false})`, so the two
  `@test_throws nodatatype` of the testset `per-particle parameters` fail, 8 failures in all,
  in the CI job `Julia pre` of `main` (`01c1159`) and of PR #32. The fix matches the exception type
  and the function name, not the printed argument types.
- **kind:** defect
- **found:** PR #32
