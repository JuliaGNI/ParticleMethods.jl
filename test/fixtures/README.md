# Test fixtures

## `particle_list_v0.2.0.h5`

A `ParticleList` written at the root of the file by the `h5save` of ParticleMethods `v0.2.0`, so
that the tests read a file in the format that users of that release hold. The testset
`a file of version 0.2.0 loads` of `test/particle_list.jl` builds the same list and compares.

The list:

- element type `Float64`, 7 rows and 5 particles, with `list[i, j] = 10i + j`;
- the variables `x = 1:3`, `v = 4:6`, `z = 1:6` and `w = 7`;
- the parameters `b = 2.5` and `a = [1, 2]`, given in that order;
- the species `e` (charge −1, mass 1) and `i` (charge 1, mass 1836), with the species index
  `[1, 2, 1, 2, 1]`.

The file was written with Julia 1.13.5 and HDF5.jl 0.17.5. To write it again, from the root of a
ParticleMethods checkout:

```sh
dir=$(mktemp -d)
git archive v0.2.0 | tar -x -C "$dir"
julia --startup-file=no --project="$dir" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="$dir" write_fixture.jl test/fixtures/particle_list_v0.2.0.h5
```

where `write_fixture.jl` holds:

```julia
using HDF5
using ParticleMethods

list = Float64[10i + j for i in 1:7, j in 1:5]
pl = ParticleList(list; variables = (x = 1:3, v = 4:6, z = 1:6, w = 7),
    parameters = (b = 2.5, a = [1, 2]),
    species = [Species(:e, -1, 1), Species(:i, 1, 1836)],
    speciesindex = [1, 2, 1, 2, 1])
h5open(file -> ParticleMethods.h5save(file, pl), ARGS[1], "w")
```
