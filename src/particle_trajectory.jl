
"""
    ParticleTrajectory(h5::H5DataStore, pl::ParticleList, t₀, nsteps::Integer; path = "/",
                       chunk = nothing, flush = true)
    ParticleTrajectory(h5::H5DataStore; path = "/", flush = true)

A particle list stored time step by time step in the group `path` of the HDF5 file or group `h5`.
The variables, parameters, per-particle parameters and species are written once, as
[`h5save`](@ref) writes them for one list; the matrix of each step is a slice of one dataset:

```
<path>/                     attribute nstored::Int, the number of steps written
<path>/particles            (nd, np, nsteps), unlimited along the last axis
<path>/t                    (nsteps,), unlimited, of the type of t₀
<path>/variables, parameters, particle_parameters, species    as h5save writes them
```

`particles[:, :, k]` is the state at the time `t[k]`, and step 1 is the initial state. The
attribute `nstored` marks the steps written: `push!` writes the slice and the time of the next
step, and then sets `nstored`, so a step is committed only by the counter. The slices after
`nstored` are not part of the trajectory and read as zeros, or as the data of a write that failed
before its counter, which the next `push!` writes over. No committed step is written again.

The first form creates the trajectory: it writes the fixed data of `pl`, creates `particles` and
`t` for `nsteps` steps, the initial state included, writes `pl.list` and `t₀` as step 1, and sets
`nstored = 1`. The chunk of `particles` is one step, `(max(nd, 1), max(np, 1), 1)`, or the keyword
`chunk`; the chunk of `t` is `(min(nsteps, 1024),)`. It throws an `ArgumentError` before it writes
anything for `nsteps < 1`, and for a group that holds one or more of the objects `particles`, `t`,
`variables`, `parameters`, `particle_parameters` and `species`, that is a list or a trajectory, or
that has an attribute `nstored`. A group that holds other objects keeps them. A list that
`h5save` refuses throws the error of `h5save`. The element type of the list and the type of `t₀`
must each be a type that HDF5 writes and reads back as itself: `Int8`, `UInt8`, `Int16`,
`UInt16`, `Int32`, `UInt32`, `Int64`, `UInt64`, `Float32`, `Float64`, or a complex type of one of
these. The element type may also be `Bool`, and `t₀` may also be a `String`; a `Bool` time is
refused, because a time axis of two values has no use. A list of a complex element type holds no
particles: every particle has a species, and a [`Species`](@ref) needs a positive mass, which no
complex number is. Any other type throws an `ArgumentError`: HDF5 has no datatype for `Float16`,
`Int128` or `Char`, cannot write a `BigFloat`, and reads a struct type, such as `Rational{Int}`,
back as named tuples and a `SubString` back as a `String`; `Complex{Bool}` is refused for both
types. Each of these errors is thrown before anything is written.

The second form opens the trajectory of the group `path`: read-only on a file opened `"r"`, and for
`push!` on a file opened `"r+"`. A group without the attribute `nstored`, or whose `particles` do
not have three dimensions, throws an `ArgumentError`.
[`h5load`](@ref)`(ParticleTrajectory, h5; path)` is the same.

With `flush = true`, the constructor flushes the file after step 1 and `push!` after each step, so
a crash loses at most the step in progress. The trajectory holds the open group and datasets; it
does not own the file, which the caller opens and closes. `traj[k]` reads step `k` as a
[`ParticleList`](@ref), and `traj[r]` reads the steps of the unit range `r` as an array. A
`ParticleTrajectory` is not an `AbstractVector`.

A restart opens the file with `"r+"`, opens the trajectory, builds its state from `traj[end]`, and
continues with `push!`.
"""
struct ParticleTrajectory{T, TT, FT <: NamedTuple}
    group::Group
    particles::Dataset
    t::Dataset
    fixed::FT
    flush::Bool

    function ParticleTrajectory{T, TT}(
            group::Group, particles::Dataset, t::Dataset, fixed::NamedTuple,
            flush::Bool) where {T, TT}
        new{T, TT, typeof(fixed)}(group, particles, t, fixed, flush)
    end
end

const _TRAJECTORY_OBJECTS = (
    "particles", "t", "variables", "parameters", "particle_parameters", "species")

# The number types that HDF5 writes and reads back as themselves. `Bool` reads back as itself too;
# the constructor takes it as an element type, but not as a time type, because a time axis of two
# values has no use.
const _HDF5_REAL_TYPES = (
    Int8, UInt8, Int16, UInt16, Int32, UInt32, Int64, UInt64, Float32, Float64)
const _HDF5_REAL_NAMES = join(_HDF5_REAL_TYPES, ", ") * " and their complex types"

# one of these types or its complex type; a subtype test would also take a union of them, a complex
# type of such a union, and `Union{}`, which have no HDF5 datatype
_roundtrips(S::Type) = any(R -> S === R || S === Complex{R}, _HDF5_REAL_TYPES)

function ParticleTrajectory(h5::H5DataStore, pl::ParticleList{T}, t₀, nsteps::Integer;
        path::AbstractString = "/", chunk = nothing, flush::Bool = true) where {T}
    nsteps ≥ 1 ||
        throw(ArgumentError("a ParticleTrajectory needs nsteps ≥ 1, got $nsteps"))
    nsteps = Int(nsteps) # HDF5 takes the dimensions of a dataset as tuples of `Int`
    bounds = _check_fixed(pl)
    nd, np = size(pl)
    pchunk = something(chunk, (max(nd, 1), max(np, 1), 1))
    _roundtrips(T) || T === Bool ||
        throw(ArgumentError(
            "a ParticleTrajectory cannot store the element type $T; it stores " *
            "$_HDF5_REAL_NAMES, and Bool"))
    # a reopened trajectory reads a string time back as a `String`
    _roundtrips(typeof(t₀)) || t₀ isa String ||
        throw(ArgumentError(
            "a ParticleTrajectory cannot store the time type $(typeof(t₀)); it stores " *
            "$_HDF5_REAL_NAMES, and times of type String"))
    ptype = datatype(T)
    ttype = datatype(typeof(t₀))

    group = _create_group(h5, path)
    any(name -> haskey(group, name), _TRAJECTORY_OBJECTS) && throw(ArgumentError(
        "the group \"$path\" holds objects of a ParticleList or a ParticleTrajectory; a " *
        "ParticleTrajectory needs a group without $(_TRAJECTORY_OBJECTS)"))
    haskey(attributes(group), "nstored") && throw(ArgumentError(
        "the group \"$path\" has an attribute nstored, the counter of a ParticleTrajectory"))

    particles = create_dataset(
        group, "particles", ptype, ((nd, np, nsteps), (nd, np, -1)); chunk = pchunk)
    t = create_dataset(group, "t", ttype, ((nsteps,), (-1,)); chunk = (min(nsteps, 1024),))
    close(ptype)
    close(ttype)
    _write_fixed(group, pl, bounds)
    particles[:, :, 1] = pl.list
    t[1] = t₀
    write_attribute(group, "nstored", 1)
    flush && Base.flush(group)
    ParticleTrajectory{T, typeof(t₀)}(group, particles, t, _read_fixed(group), flush)
end

function ParticleTrajectory(h5::H5DataStore; path::AbstractString = "/", flush::Bool = true)
    group = h5[path]
    haskey(attributes(group), "nstored") ||
        throw(ArgumentError("the group \"$path\" has no attribute nstored, so it holds no " *
                            "ParticleTrajectory"))
    particles = group["particles"]
    ndims(particles) == 3 || throw(ArgumentError(
        "the dataset particles of the group \"$path\" has $(ndims(particles)) dimensions, " *
        "expected 3"))
    t = group["t"]
    # the type that HDF5 reads a time as: `String` for a string, whose `eltype(t)` is `Cstring`
    ParticleTrajectory{eltype(particles), eltype(t[1:1])}(
        group, particles, t, _read_fixed(group), flush)
end

"""
    h5load(ParticleTrajectory, h5::H5DataStore; path = "/")

Open the [`ParticleTrajectory`](@ref) of the group `path` of the HDF5 file or group `h5`. It is
`ParticleTrajectory(h5; path)`. GeometricBase's file-path form `h5load(T, fpath)` closes the file
before it returns, so `h5load(ParticleTrajectory, fpath)` throws an `ArgumentError`; open the file
yourself and call this form.
"""
function h5load(::Type{ParticleTrajectory}, h5::H5DataStore; path::AbstractString = "/")
    ParticleTrajectory(h5; path = path)
end

function h5load(::Type{ParticleTrajectory}, fpath::AbstractString, args...; kwargs...)
    throw(ArgumentError(
        "h5load(ParticleTrajectory, \"$fpath\") would close the file before it returns; open " *
        "the file with h5open and call h5load(ParticleTrajectory, h5; path)"))
end

"""
    push!(traj::ParticleTrajectory, pl::ParticleList, t) -> traj
    push!(traj::ParticleTrajectory, state::AbstractMatrix, t) -> traj

Write `pl.list`, or `state`, and the time `t` as the step `length(traj) + 1` of `traj`. The slice
of `particles` is written first, then `t`, then the counter `nstored`, and then, with
`flush = true`, the file is flushed. When the datasets hold no further step, `push!` first grows
`particles` and `t` by one step.

A matrix whose size is not the `(nd, np)` of the trajectory throws a `DimensionMismatch`, and a time
that does not convert to the time type of the trajectory an `InexactError`, both before anything is
written. `push!` does not compare the variables, parameters or species of `pl` with those of the
file. The matrix is converted to the element type of the trajectory before anything is written, so
a matrix of element type `Any` is stored, and one that does not convert throws.
"""
function Base.push!(traj::ParticleTrajectory, pl::ParticleList, t)
    push!(traj, pl.list, t)
end

function Base.push!(
        traj::ParticleTrajectory{T, TT}, state::AbstractMatrix, t) where {T, TT}
    nd, np = size(traj.particles)
    size(state) == (nd, np) || throw(DimensionMismatch(
        "a state of size $(size(state)) cannot be pushed to a ParticleTrajectory of size " *
        "$((nd, np))"))
    # HDF5 writes an array of a concrete element type only
    data = convert(Matrix{T}, state)::Matrix{T}
    tk = convert(TT, t)
    k = length(traj) + 1
    k > size(traj.particles, 3) && set_extent_dims(traj.particles, (nd, np, k))
    k > length(traj.t) && set_extent_dims(traj.t, (k,))
    traj.particles[:, :, k] = data
    traj.t[k] = tk
    counter = attributes(traj.group)["nstored"]
    write(counter, k)
    close(counter)
    traj.flush && Base.flush(traj.group)
    return traj
end

"""
    length(traj::ParticleTrajectory)

Return the number of steps of `traj`, the initial step included: the attribute `nstored` of its
group, read from the file.
"""
Base.length(traj::ParticleTrajectory) = Int(read_attribute(traj.group, "nstored"))::Int

"""
    timesteps(traj::ParticleTrajectory)

Return the times of the steps of `traj`, `t[1:length(traj)]`, as a vector of the type of `t₀`.
"""
function timesteps(traj::ParticleTrajectory{T, TT}) where {T, TT}
    convert(Vector{TT}, traj.t[1:length(traj)])::Vector{TT}
end

"""
    traj[k::Integer] -> ParticleList
    traj[r::AbstractUnitRange{<:Integer}] -> Array{T, 3}

`traj[k]` reads step `k` of `traj` from the file, as a new [`ParticleList`](@ref) with the
variables, parameters, per-particle parameters and species of the trajectory. The list owns its
matrix and its parameters, so a write to one list leaves every other list unchanged. `traj[r]`
reads the matrices of the steps `r`, `particles[:, :, r]`, into one array. A `k` or an `r` outside
`1:length(traj)` throws a `BoundsError`; `traj[end]` is the last step written.
"""
function Base.getindex(traj::ParticleTrajectory{T}, k::Integer) where {T}
    1 ≤ k ≤ length(traj) || throw(BoundsError(traj, k))
    fixed = traj.fixed
    owned = (parameters = map(copy, fixed.parameters),
        particle_parameters = map(copy, fixed.particle_parameters))
    ParticleList(convert(Matrix{T}, traj.particles[:, :, k])::Matrix{T}; merge(fixed, owned)...)
end

function Base.getindex(
        traj::ParticleTrajectory{T}, r::AbstractUnitRange{<:Integer}) where {T}
    isempty(r) || (first(r) ≥ 1 && last(r) ≤ length(traj)) || throw(BoundsError(traj, r))
    nd, np = size(traj.particles)
    isempty(r) && return Array{T, 3}(undef, nd, np, 0)
    # HDF5 selects a hyperslab only with ranges of `Int`
    convert(Array{T, 3}, traj.particles[:, :, UnitRange{Int}(r)])::Array{T, 3}
end

"""
    firstindex(traj::ParticleTrajectory)
    lastindex(traj::ParticleTrajectory)
    eachindex(traj::ParticleTrajectory)

The indices of the steps of `traj`: `1`, `length(traj)` and `1:length(traj)`.
"""
Base.firstindex(::ParticleTrajectory) = 1
Base.lastindex(traj::ParticleTrajectory) = length(traj)
Base.eachindex(traj::ParticleTrajectory) = 1:length(traj)
