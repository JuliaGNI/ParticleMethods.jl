"""
    ParticleMethods

Data structures for particles and particle lists: [`Particle`](@ref) and
[`ParticleList`](@ref), with named access to parts of the state and to parameters.
"""
module ParticleMethods

using HDF5: H5DataStore, create_group, datatype, delete_object, h5open
using HDF5: Dataset, Group, attributes, create_dataset, read_attribute, set_extent_dims,
            write_attribute

import GeometricBase: h5save, h5load, timesteps

include("hdf5_utils.jl")

include("species.jl")

export Species
export charge
export mass
export species

include("particle.jl")

export Particle

include("particle_list.jl")

export ParticleList
export eachparticle
export chargeweights

include("particle_trajectory.jl")

export ParticleTrajectory

end # module
