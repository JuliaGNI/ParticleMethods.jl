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

### K5 · `h5save` fails partway on a parameter whose element type HDF5 cannot write, and leaves a half-written list.

- **location:** `src/particle_list.jl` `function h5save(`
- **evidence:** The constructor accepts a list-wide or per-particle parameter of any element
  type, and `h5save` checks nothing before it writes. For an element type that HDF5 has no type
  for, it throws after it has written `variables` and part of `parameters` or
  `particle_parameters`, and before `particles` and `species`. The group then holds a list, so a
  second save needs `overwrite = true`. Probe on Julia 1.13, a list
  `ParticleList(zeros(2, 2); variables = (x = 1, v = 2), particle_parameters = (w = w,))`, and the
  same with `parameters = (w = w,)`, saved with `h5save(file, pl; path = "/g")`:

  ```
  Any as particle_parameters: MethodError; left ["parameters", "particle_parameters", "variables"]
  Any as parameters: MethodError; left ["parameters", "variables"]
  Real as particle_parameters: MethodError; left ["parameters", "particle_parameters", "variables"]
  Union{Missing,Float64} as particle_parameters: MethodError; left ["parameters", "particle_parameters", "variables"]
  Symbol as particle_parameters: ErrorException; left ["parameters", "particle_parameters", "variables"]
  Symbol as parameters: ErrorException; left ["parameters", "variables"]
  ```

  The list-wide case fails the same way on `ac2341f`, before the per-particle parameters.
- **kind:** found late
- **found:** 2026-12-14

### K6 · `h5save` throws for a list-wide parameter that is a strided view, a lazy transpose or a range.

- **location:** `src/particle_list.jl` `params[string(key)] = p.params[key]`
- **evidence:** The writer passes each list-wide parameter to HDF5 as it is, and HDF5 writes
  only arrays with the strides of an `Array`. The constructor accepts these values, and the save
  fails after it has written `variables` and part of `parameters`, so the group holds part of a
  list and a second save needs `overwrite = true`. The writer of
  the per-particle parameters converts each one with `convert(Array, …)` first. Probe on Julia
  1.13 with `m = [1.0 2.0; 3.0 4.0]` and `parameters = (a = a,)`, on `ac2341f` and on the head of
  this branch alike:

  ```
  row view: ArgumentError: Cannot read/write arrays with a different stride than `Array`; left ["parameters", "variables"]
  transpose: ArgumentError: Cannot read/write arrays with a different stride than `Array`; left ["parameters", "variables"]
  permuted: ArgumentError: Cannot read/write arrays with a different stride than `Array`; left ["parameters", "variables"]
  range: MethodError: no method matching strides(::UnitRange{Int64})
  ```

  Here `row view` is `view(m, 1, :)`, `transpose` is `transpose(m)`, `permuted` is
  `PermutedDimsArray(m, (2, 1))` and `range` is `1:3`.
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
