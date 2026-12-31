# ParticleMethods.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliagni.github.io/ParticleMethods.jl/stable)
[![Latest](https://img.shields.io/badge/docs-latest-blue.svg)](https://juliagni.github.io/ParticleMethods.jl/latest)
[![PkgEval Status](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/P/ParticleMethods.svg)](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/P/ParticleMethods.html)
[![Build Status](https://github.com/JuliaGNI/ParticleMethods.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/ParticleMethods.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/JuliaGNI/ParticleMethods.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/ParticleMethods.jl)

`ParticleMethods.jl` provides vector- and matrix-backed data structures for particle methods, with
named view access to state variables, list-wide and per-particle parameters, and multi-species
charge and mass metadata. It also provides lazy charge-weighted particle weights and HDF5
persistence for snapshots and incremental multi-step trajectories, integrating with
[GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl).

## Features

- **`Particle`**: wraps an `AbstractVector` state with named views (`variables`) and
  metadata (`parameters`) accessible via property syntax (for example `p.x`, `p.v`, `p.w`).
- **`ParticleList` and `eachparticle`**: stores particle states column-wise in an `AbstractMatrix`
  with named row views (`variables`), list-wide `parameters`, per-particle array parameters
  (`particle_parameters`), view-backed column indexing and assignment (`pl[i]`, `pl[i] = p`), and
  lazy iteration over `Particle` views.
- **Multi-species support**: `Species`, `species`, `charge`, and `mass` attach named positive-mass
  species with charges to particles in a `ParticleList` using a compact `speciesindex` (a
  constant-memory read-only range of ones for single-species lists).
- **Lazy charge-weighted weights**: `chargeweights(pl)` returns a lazy $1 \times n_p$
  `AbstractMatrix` view whose `[1, i]` entry is `charge(pl, i) * w_i`, suitable for charge
  deposition without allocating.
- **HDF5 snapshots and trajectories**: `GeometricBase.h5save` and `GeometricBase.h5load` save and
  load `ParticleList` snapshots, while `ParticleTrajectory` appends and reads crash-resilient,
  unlimited-axis HDF5 time-series trajectories (`push!`, `traj[k]`, `traj[r]`,
  `GeometricBase.timesteps(traj)`).

## Installation

`ParticleMethods.jl` requires Julia 1.12 or later. Install it from the Julia REPL package mode:

```julia
]add ParticleMethods
```

## Quick Start

### Single particle

```julia
using ParticleMethods

p = Particle([1.0, 0.0, 0.0, 0.5, 0.2, 0.0, 0.1];
             variables = (x = 1:3, v = 4:6, z = 1:6, w = 7))
p.x   # view of state[1:3]
p.v   # view of state[4:6]
p.w   # 0-dimensional view of state[7]
```

### Multi-species `ParticleList` and `chargeweights`

```julia
using ParticleMethods

# 4 particles with 3 position and 3 velocity components
state = rand(6, 4)
weights = [0.25, 0.25, 0.5, 0.5]
sp = [Species(:e, -1.0, 0.5), Species(:i, 1.0, 1836.0)]

pl = ParticleList(state;
                  variables = (x = 1:3, v = 4:6, z = 1:6),
                  parameters = (dt = 0.01,),
                  particle_parameters = (w = weights,),
                  species = sp,
                  speciesindex = [1, 1, 2, 2])

pl.x                    # 3 × 4 view of positions
pl.w                    # per-particle weights vector
pl.dt                   # list-wide parameter
charge(pl, 1)           # -1.0
mass(pl, 3)             # 1836.0
cw = chargeweights(pl)  # lazy 1 × 4 matrix with cw[1, i] == charge(pl, i) * w[i]

for p in eachparticle(pl)
    p.x .+= pl.dt .* p.v
end
```

### HDF5 snapshots and trajectories

This example also requires `GeometricBase` and `HDF5` in the active environment
(`]add GeometricBase HDF5`).

```julia
using GeometricBase: h5save, h5load, timesteps
using HDF5: h5open
using ParticleMethods

# Save and load a single snapshot
h5save("snapshot.h5", pl)
pl_loaded = h5load(ParticleList, "snapshot.h5")

# Record and read a multi-step trajectory
h5open("trajectory.h5", "w") do file
    traj = ParticleTrajectory(file, pl, 0.0, 2; path = "/traj")
    pl.x .+= pl.dt .* pl.v
    push!(traj, pl, pl.dt)
end

h5open("trajectory.h5", "r") do file
    traj = h5load(ParticleTrajectory, file; path = "/traj")
    ts = timesteps(traj)   # [0.0, 0.01]
    pl_last = traj[end]    # ParticleList at the final step
    states = traj[1:2]     # 6 × 4 × 2 array of state matrices
end
```

## Documentation

Full API reference and usage guides are available in the
[stable documentation](https://juliagni.github.io/ParticleMethods.jl/stable) and the
[latest documentation](https://juliagni.github.io/ParticleMethods.jl/latest). `ParticleMethods.jl`
is part of the [JuliaGNI](https://github.com/JuliaGNI) ecosystem and extends the HDF5 persistence
interface of [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl).

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git-hook setup and checks.
