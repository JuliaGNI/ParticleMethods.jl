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

### K6 · `h5save` throws for a list-wide parameter that is a strided view, a lazy transpose, a range or a `BitArray`.

- **location:** `src/particle_list.jl` `params[string(key)] = p.params[key]`
- **evidence:** The writer passes each list-wide parameter to HDF5 as it is, and HDF5 writes
  only arrays with the strides of an `Array`. The constructor accepts these values, and the save
  fails after it has written `variables` and part of `parameters`, so the group holds part of a
  list and a second save needs `overwrite = true`. The writer of the per-particle parameters
  converts each one with `convert(Array, …)` first. Probe on Julia 1.13 with
  `m = [1.0 2.0; 3.0 4.0]` and `parameters = (a = a,)`, on `ac2341f` and on `2aca02d` alike:

  ```
  row view: ArgumentError: Cannot read/write arrays with a different stride than `Array`; left ["parameters", "variables"]
  transpose: ArgumentError: Cannot read/write arrays with a different stride than `Array`; left ["parameters", "variables"]
  permuted: ArgumentError: Cannot read/write arrays with a different stride than `Array`; left ["parameters", "variables"]
  range: MethodError: no method matching strides(::UnitRange{Int64})
  ```

  Here `row view` is `view(m, 1, :)`, `transpose` is `transpose(m)`, `permuted` is
  `PermutedDimsArray(m, (2, 1))` and `range` is `1:3`. A `BitVector`, `parameters = (a =
  trues(3),)`, fails on the same call:
  `MethodError: no method matching strides(::BitVector); left ["parameters", "variables"]`.
- **kind:** defect
- **found:** 2026-12-14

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

### K8 · `h5save` throws partway for a list-wide parameter that is a scalar of a compound type, such as a tuple or a `Rational`.

- **location:** `src/particle_list.jl` `params[string(key)] = p.params[key]`
- **evidence:** HDF5 has a compound datatype for such a value, so the check of the datatypes
  passes, but it writes a scalar only of a native type. The save then fails after it has written
  `variables` and part of `parameters`, so the group holds part of a list and a second save needs
  `overwrite = true`. Probe on Julia 1.13 and HDF5 0.17.5, a list
  `ParticleList(zeros(2, 2); variables = (x = 1, v = 2), parameters = (a = a,))` saved with
  `h5save(file, pl; path = "/g")`:

  ```
  (1, 2): MethodError: no method matching unsafe_convert(::Type{Ptr{Nothing}}, ::Tuple{Int64, Int64}); left ["parameters", "variables"]
  (b = 1.0, c = 2): MethodError: no method matching unsafe_convert(::Type{Ptr{Nothing}}, ::@NamedTuple{b::Float64, c::Int64}); left ["parameters", "variables"]
  1//2: MethodError: no method matching unsafe_convert(::Type{Ptr{Nothing}}, ::Rational{Int64}); left ["parameters", "variables"]
  ```

  The writer of `ac2341f` writes each list-wide parameter the same way.
- **kind:** defect
- **found:** PR #30
