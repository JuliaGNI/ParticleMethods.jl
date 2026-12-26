
# The bounds that `h5save` writes for a variable index, and the index that they give back. A vector
# of consecutive integers is written as the unit range that it equals.
_index_bounds(i::Integer) = [i]
_index_bounds(r::AbstractUnitRange) = [first(r), last(r)]
function _index_bounds(i)
    i isa AbstractVector{<:Integer} && !isempty(i) && i == first(i):last(i) &&
        return [first(i), last(i)]
    throw(ArgumentError(
        "h5save writes a variable index as an integer or a unit range, got $i"))
end

function _bounds_to_indices(indices)
    length(indices) == 1 ? indices[begin] : indices[begin]:indices[end]
end

# `nt` with its names in sorted order. The order comes from the type, so the result infers.
@generated function _sort_ntuple(nt::NamedTuple{N}) where {N}
    :(NamedTuple{$(Tuple(sort(collect(N))))}(nt))
end

"""
    ParticleList(list::AbstractMatrix; variables = NamedTuple(), parameters = NamedTuple(),
                 particle_parameters = NamedTuple(), species = [Species(:default, 1, 1)],
                 speciesindex = nothing)
    ParticleList(DT, np, nd; variables = NamedTuple(), parameters = NamedTuple(),
                 particle_parameters = NamedTuple(), species = [Species(:default, 1, 1)],
                 speciesindex = nothing)
    ParticleList(x, v, w; parameters = NamedTuple(), particle_parameters = NamedTuple(),
                 species = [Species(:default, 1, 1)], speciesindex = nothing)
    ParticleList(h5::H5DataStore, path = "/")
    ParticleList(fpath::AbstractString, path = "/")

A list of particles, stored as the columns of the matrix `list`. Each column is the state of one
particle, and `pl[i]` is that particle as a [`Particle`](@ref), built on demand as a view into the
column. `pl[i] = p` copies the state of the particle `p` into that column, and the value of each
per-particle parameter of the list that `p` carries into the slice of particle `i`, so a reorder
by assignment keeps each value with its particle. `pl[i, j]` indexes `list`. The particle `p` must
have the layout of the list: the same variables, each at the same indices of its state, and a
parameter of the size of the slice for each per-particle parameter. Another layout or a missing
parameter throws an `ArgumentError`, another length of the state or another size of a parameter a
`DimensionMismatch`, before anything is copied. The list-wide parameters of `p` are not copied.

`variables` maps names to row indices or row ranges of `list`, `parameters` maps names to values
for the whole list, and `particle_parameters` maps names to values with one entry per particle;
the list stores each of them in the order of their names. Each name is a property of the list and
of its particles: `pl.x` is a view into the rows of a variable `x` for all particles, and the
stored value for a parameter. The names must not repeat each other, the field names `list`,
`views`, `params`, `variables`, `indices`, `species`, `speciesindex` and `pparams`, or the field
name `state` of a `Particle`; a name that does throws an `ArgumentError`.

A per-particle parameter holds a quantity of each particle that is not part of the state, such as
a constant weight. It is an array indexed from 1 whose last axis has length `np`, and any other
value throws an `ArgumentError`. The list stores the array itself, not a copy, with its own
element type, so a later write to the caller's array shows in the list. `pl.w` is that array, and
the particle `pl[i]` has the parameter `w` as the view `selectdim(pl.w, ndims(pl.w), i)`: a
`1 × np` matrix gives each particle a vector of length one, as a variable `w = 3:3` does, and a
vector gives a zero-dimensional view, as a variable `w = 3` does. A write through the view
changes the list's array. The caller must not resize a stored array, for example with `push!` or
`resize!`: the list checks the length of its last axis only when it is built.

`species` is the table of particle species, each a [`Species`](@ref) with a charge and a mass, and
`speciesindex` gives the species of each particle as an index into that table. The list stores a
copy of both, the table converted to the element type of `list` and the index to `Int`, so a later
write to the caller's vectors leaves the list valid. A list built without `species` holds one
species with charge and mass one, and a read-only index of ones that takes no memory per particle,
so `chargeweights(pl)[1, i]` is the weight `w_i` of particle `i`. A list with more than one species
needs an explicit `speciesindex` of length `np`, with every index in `1:length(species)`.

The second form makes a zero list of element type `DT` with `np` particles of `nd` components.
The third form stacks positions `x`, velocities `v` and weights `w`, and defines the variables
`x`, `v`, `z` (positions and velocities) and `w`. Each of `x`, `v` and `w` is a matrix with one
column per particle, or, if all three are vectors, a single row with one entry per particle. A
vector beside matrices is the column of a single particle. The last two forms read a list that
[`h5save`](@ref) wrote, from a group `path` of an HDF5 file or from the file at `fpath`. A group
that holds a [`ParticleTrajectory`](@ref) throws an `ArgumentError`.
"""
struct ParticleList{T, ST <: AbstractMatrix{T}, VT <: NamedTuple, PT <: NamedTuple,
    VART <: NamedTuple, IND <: NamedTuple, SIT <: AbstractVector{Int}, PPT <: NamedTuple}
    list::ST
    views::VT
    params::PT
    variables::VART
    indices::IND
    species::Vector{Species{T}}
    speciesindex::SIT
    pparams::PPT

    function ParticleList(
            list, views, params, variables, indices, species, speciesindex, pparams)
        isdisjoint(keys(params), keys(pparams)) || throw(ArgumentError(
            "the names of the parameters and the per-particle parameters must be distinct, " *
            "got $(keys(params)) and $(keys(pparams))"))
        allparams = merge(params, pparams)
        _check_names(ParticleList, views, allparams)
        _check_names(Particle, views, allparams)
        foreach(
            (name, a) -> _check_particle_parameter(name, a, size(list, 2)), keys(pparams),
            values(pparams))
        length(speciesindex) == size(list, 2) || throw(ArgumentError(
            "speciesindex has length $(length(speciesindex)), expected $(size(list, 2))"))
        Base.has_offset_axes(speciesindex) && throw(ArgumentError(
            "speciesindex is indexed from $(firstindex(speciesindex)), expected 1"))
        all(in(eachindex(species)), speciesindex) || throw(ArgumentError(
            "speciesindex lies outside 1:$(length(species))"))
        new{eltype(list), typeof(list), typeof(views), typeof(params),
            typeof(variables), typeof(indices), typeof(speciesindex), typeof(pparams)}(
            list, views, params, variables, indices, species, speciesindex, pparams)
    end
end

# A per-particle parameter is an array indexed from 1 whose last axis holds one entry per particle.
function _check_particle_parameter(name::Symbol, a, np::Int)
    a isa AbstractArray || throw(ArgumentError(
        "the per-particle parameter $name is not an array, got a $(typeof(a))"))
    ndims(a) ≥ 1 || throw(ArgumentError(
        "the per-particle parameter $name has no axis, expected its last axis to have " *
        "length $np"))
    Base.has_offset_axes(a) && throw(ArgumentError(
        "the per-particle parameter $name is indexed from $(map(first, axes(a))), expected 1"))
    size(a, ndims(a)) == np || throw(ArgumentError(
        "the last axis of the per-particle parameter $name has length $(size(a, ndims(a))), " *
        "expected $np"))
    return nothing
end

# The entries of particle `i` in each per-particle parameter, as views along the last axis.
function _particle_slices(pparams::NamedTuple, i::Integer)
    map(a -> selectdim(a, ndims(a), i), pparams)
end

function ParticleList(
        list::AbstractMatrix; variables = NamedTuple(), parameters = NamedTuple(),
        particle_parameters = NamedTuple(),
        species = [Species(:default, one(eltype(list)), one(eltype(list)))],
        speciesindex = nothing)
    svariables = _sort_ntuple(variables)
    sparameters = _sort_ntuple(parameters)
    sparticle_parameters = _sort_ntuple(particle_parameters)
    views = map(idx_range -> view(list, idx_range, :), svariables)
    vars = map(v -> eachslice(v; dims = ndims(v)), views)

    if speciesindex === nothing
        length(species) > 1 && throw(ArgumentError(
            "a ParticleList with $(length(species)) species needs an explicit speciesindex"))
        # a read-only vector of ones in constant memory
        index = StepRangeLen(1, 0, size(list, 2))
    else
        index = speciesindex isa AbstractVector{Int} ? copy(speciesindex) :
                collect(Int, speciesindex)
    end

    table = Species{eltype(list)}.(species)
    ParticleList(
        list, views, sparameters, vars, svariables, table, index, sparticle_parameters)
end

function ParticleList(::Type{DT}, np::Int, nd::Int; kwargs...) where {DT}
    ParticleList(zeros(DT, nd, np); kwargs...)
end

function ParticleList(
        x::AbstractVecOrMat{DT}, v::AbstractVecOrMat{DT}, w::AbstractVecOrMat{DT};
        kwargs...) where {DT}
    nx, nv, nw = size(x, 1), size(v, 1), size(w, 1)
    vars = (x = 1:nx, v = (nx + 1):(nx + nv), z = 1:(nx + nv),
        w = (nx + nv + 1):(nx + nv + nw))
    ParticleList(vcat(x, v, w); variables = vars, kwargs...)
end

function ParticleList(x::AbstractVector{DT}, v::AbstractVector{DT}, w::AbstractVector{DT};
        kwargs...) where {DT}
    ParticleList(reshape(x, 1, :), reshape(v, 1, :), reshape(w, 1, :); kwargs...)
end

# `views` and `variables` follow from `list` and `indices`.
function Base.:(==)(pl1::ParticleList{T1, ST1}, pl2::ParticleList{
        T2, ST2}) where {T1, T2, ST1, ST2}
    (
        T1 == T2 && ST1 == ST2
        && pl1.list == pl2.list
        && pl1.indices == pl2.indices
        && pl1.params == pl2.params
        && pl1.pparams == pl2.pparams
        && pl1.species == pl2.species
        && pl1.speciesindex == pl2.speciesindex)
end

@inline function Base.hasproperty(::ParticleList{T, ST, VT, PT, VART, IND, SIT, PPT},
        s::Symbol) where {T, ST, VT, PT, VART, IND, SIT, PPT}
    hasfield(VT, s) || hasfield(PT, s) || hasfield(PPT, s) || hasfield(ParticleList, s)
end

@inline function Base.getproperty(p::ParticleList{T, ST, VT, PT, VART, IND, SIT, PPT},
        s::Symbol) where {T, ST, VT, PT, VART, IND, SIT, PPT}
    if hasfield(VT, s)
        return getfield(p, :views)[s]
    elseif hasfield(PT, s)
        return getfield(p, :params)[s]
    elseif hasfield(PPT, s)
        return getfield(p, :pparams)[s]
    else
        return getfield(p, s)
    end
end

function Base.propertynames(::ParticleList{T, ST, VT, PT, VART, IND, SIT, PPT},
        private::Bool = false) where {T, ST, VT, PT, VART, IND, SIT, PPT}
    (fieldnames(VT)..., fieldnames(PT)..., fieldnames(PPT)..., fieldnames(ParticleList)...)
end

Base.eltype(::ParticleList{T}) where {T} = T

# iteration yields `Particle`s, not elements of type `eltype`
Base.IteratorEltype(::Type{<:ParticleList}) = Base.EltypeUnknown()

Base.length(pl::ParticleList) = size(pl.list, 2)

Base.size(pl::ParticleList) = size(pl.list)

function Base.getindex(pl::ParticleList, i::Integer)
    Particle(view(pl.list, :, i); variables = pl.indices,
        parameters = merge(pl.params, _particle_slices(pl.pparams, i)))
end

Base.getindex(pl::ParticleList, i, j) = pl.list[i, j]

# `p` has the layout of `pl` when it has the variables of `pl`, each a view of the elements of
# `p.state` that the index of `pl` selects. Each view is compared with the view that the index
# gives on `p.state`, so a range and a vector of the same indices are the same layout.
function _same_layout(pl::ParticleList, p::Particle)
    views = _sort_ntuple(p.views)
    keys(views) == keys(pl.indices) || return false
    all(map((w, idx) -> _same_view(p.state, w, view(p.state, idx)), values(views),
        values(pl.indices)))
end

# Two views of an array select the same elements when they have the same parent and the same
# parent indices. A view of a range by a range is a range, with neither, so two views of a range
# are compared by value: a range with a step other than zero takes each value once, so equal values
# are equal indices, and a range with step zero holds one value, which every layout reads alike.
_same_view(::AbstractRange, w, v) = w == v
_same_view(state, w, v) = _same_parent_indices(w, v)

function _same_parent_indices(w::SubArray, v::SubArray)
    parent(w) === parent(v) && parentindices(w) == parentindices(v)
end
_same_parent_indices(w, v) = false

# Broadcasting copies a source that may overlap the column before it writes, so `pl[i] = pl[i]`,
# whose source is the column itself, skips the assignment. It also repeats a source of length
# one, so the lengths are checked first, before the layout, whose views need them.
function Base.setindex!(pl::ParticleList, p::Particle, i::Integer)
    state = pl[i].state
    length(p.state) == length(state) || throw(DimensionMismatch(
        "a particle with $(length(p.state)) components cannot be assigned to a list with " *
        "$(length(state))"))
    _same_layout(pl, p) || throw(ArgumentError(
        "the layout of the particle, with the variables $(keys(p.views)), differs from the " *
        "layout of the list, $(pl.indices)"))
    slices = _particle_slices(pl.pparams, i)
    pvalues = _unalias_values(_particle_values(slices, p), slices, state)
    p.state === state || (state .= p.state)
    map((s, v) -> (s === v || (s .= v); nothing), slices, pvalues)
    return pl
end

# The values that `p` carries for the per-particle parameters whose slices are `slices`.
function _particle_values(slices::NamedTuple{N}, p::Particle) where {N}
    params = getfield(p, :params)
    all(in(keys(params)), N) || throw(ArgumentError(
        "the particle, with the parameters $(keys(params)), lacks a per-particle parameter of " *
        "the list, $N"))
    pvalues = NamedTuple{N}(params)
    all(map((s, v) -> size(s) == size(v), slices, pvalues)) || throw(DimensionMismatch(
        "the per-particle parameters of the particle have the sizes $(map(size, pvalues)), " *
        "expected $(map(size, slices))"))
    return pvalues
end

# A value that shares memory with the column or with the slice of another parameter is copied
# before anything is written, so that no write changes a value read after it; a value that is its
# own slice is left as it is.
function _unalias_values(pvalues::NamedTuple, slices::NamedTuple, state)
    targets = (state, values(slices)...)
    map((s, v) -> s === v ? v : _unalias(v, targets), slices, pvalues)
end
_unalias(v, ::Tuple{}) = v
_unalias(v, targets::Tuple) = _unalias(Base.unalias(first(targets), v), Base.tail(targets))

Base.setindex!(pl::ParticleList, X, i, j) = setindex!(pl.list, X, i, j)

Base.eachindex(pl::ParticleList) = axes(pl.list, 2)

"""
    eachparticle(pl::ParticleList)

Return a lazy iterator over the `Particle`s in `pl`. Each particle is a view into a column of
`pl.list`; `collect(eachparticle(pl))` gives them as a vector.
"""
eachparticle(pl::ParticleList) = (pl[i] for i in eachindex(pl))

function Base.iterate(pl::ParticleList, i = firstindex(pl.list, 2))
    i > lastindex(pl.list, 2) ? nothing : (pl[i], i + 1)
end

"""
    species(pl::ParticleList, i::Integer)

Return the [`Species`](@ref) of particle `i` in `pl`, that is `pl.species[pl.speciesindex[i]]`.
"""
@inline species(pl::ParticleList, i::Integer) = pl.species[pl.speciesindex[i]]

"""
    charge(pl::ParticleList, i::Integer)

Return the charge of particle `i` in `pl`, the charge of its [`Species`](@ref).
"""
@inline charge(pl::ParticleList, i::Integer) = charge(species(pl, i))

"""
    mass(pl::ParticleList, i::Integer)

Return the mass of particle `i` in `pl`, the mass of its [`Species`](@ref).
"""
@inline mass(pl::ParticleList, i::Integer) = mass(species(pl, i))

"""
    ChargeWeights{T} <: AbstractMatrix{T}

The charge-weighted weights `q_i · w_i` of the particles in a [`ParticleList`](@ref), as a lazy
`1 × np` matrix whose `[1, i]` element is the charge of particle `i` times its weight. Returned by
[`chargeweights`](@ref).
"""
struct ChargeWeights{T, PL <: ParticleList, WT <: AbstractVector} <: AbstractMatrix{T}
    parent::PL
    weights::WT
end

Base.size(cw::ChargeWeights) = (1, length(cw.parent))

@inline function Base.getindex(cw::ChargeWeights, i::Int, j::Int)
    @boundscheck checkbounds(cw, i, j)
    return charge(cw.parent, j) * cw.weights[j]
end

function _chargeweights(pl::ParticleList{T}, weights::AbstractVector) where {T}
    ChargeWeights{promote_type(T, eltype(weights)), typeof(pl), typeof(weights)}(pl, weights)
end

"""
    chargeweights(pl::ParticleList)

Return the charge-weighted weights of the particles in `pl` as a lazy `1 × np` matrix, whose
`[1, i]` element is `charge(pl, i) * w_i`, the weight of particle `i`. This is the weight a charge
deposit reads, so a deposit that weights each particle by its charge changes one argument and no
signature. The weight `w` is a variable of one row, or a per-particle parameter that is a vector
or a `1 × np` matrix; the element type of the result promotes the element types of the list and
of `w`.

It throws an `ArgumentError` when `pl` has neither a variable nor a per-particle parameter `w`,
when the variable `w` spans more than one row, or when the per-particle parameter `w` is neither a
vector nor a `1 × np` matrix.
"""
function chargeweights(pl::ParticleList)
    if haskey(pl.indices, :w)
        length(pl.indices.w) == 1 || throw(ArgumentError(
            "the variable w of the ParticleList spans $(length(pl.indices.w)) rows, expected one"))
        return _chargeweights(pl, view(pl.list, only(pl.indices.w), :))
    elseif haskey(pl.pparams, :w)
        w = pl.pparams.w
        ndims(w) == 1 && return _chargeweights(pl, w)
        ndims(w) == 2 && size(w, 1) == 1 && return _chargeweights(pl, view(w, 1, :))
        throw(ArgumentError(
            "the per-particle parameter w of the ParticleList has size $(size(w)), expected a " *
            "vector or a 1 × $(length(pl)) matrix"))
    end
    throw(ArgumentError("the ParticleList has no variable or per-particle parameter w"))
end

function ParticleList(h5::H5DataStore, path::AbstractString = "/")
    group = h5[path]
    particles = group["particles"]
    ndims(particles) == 3 && throw(ArgumentError(
        "the group \"$path\" holds a ParticleTrajectory, whose particles have one slice per " *
        "time step; read it with ParticleTrajectory(h5; path)"))
    ParticleList(read(particles); _read_fixed(group)...)
end

# The variables, parameters, per-particle parameters and species that `_write_fixed` wrote to
# `group`, as the keyword arguments of `ParticleList(list; …)`.
function _read_fixed(group)
    vars = group["variables"]
    variables = (; (Symbol(k) => _bounds_to_indices(read(vars[k])) for k in keys(vars))...)

    pgroup = group["parameters"]
    params = (; (Symbol(k) => read(pgroup[k]) for k in keys(pgroup))...)

    pparams = if haskey(group, "particle_parameters")
        ppgroup = group["particle_parameters"]
        (; (Symbol(k) => read(ppgroup[k]) for k in keys(ppgroup))...)
    else
        NamedTuple()
    end

    skwargs = if haskey(group, "species")
        s = group["species"]
        (species = Species.(Symbol.(read(s["name"])), read(s["charge"]), read(s["mass"])),
            speciesindex = read(s["index"]))
    else
        (;)
    end

    (variables = variables, parameters = params, particle_parameters = pparams, skwargs...)
end

function ParticleList(fpath::AbstractString, path::AbstractString = "/")
    h5open(fpath, "r") do file
        ParticleList(file, path)
    end
end

"""
    h5save(h5::H5DataStore, p::ParticleList; path = "/", overwrite::Bool = false)

Write the list `p` to the group `path` of the HDF5 file or group `h5`, creating the group if it
does not exist. An absolute `path`, such as the default `"/"`, starts at the root of the file, also
when `h5` is a group. The list takes the objects `particles`, `variables`, `parameters`,
`particle_parameters` and `species` of the group, and any other object of the group is kept. The
group `particle_parameters` holds one dataset per per-particle parameter, of its size and element
type; a group without it reads as a list without per-particle parameters.
[`ParticleList(h5, path)`](@ref ParticleList) and [`h5load`](@ref) read the list back. This is a
method of GeometricBase's `h5save`, whose file-path form `h5save(fpath, p; mode = "w", path,
overwrite)` opens the file and calls this method. Its default `mode = "w"` truncates an existing
file, which removes every object in it, a list included, so the check below finds nothing to
refuse; `mode = "cw"` or `mode = "r+"` opens an existing file without truncating it, and `"cw"`
also creates a missing file.

A group that holds one or more of those five objects already holds a list or a
[`ParticleTrajectory`](@ref), and `h5save` throws an `ArgumentError` before it writes anything,
unless `overwrite = true`. With `overwrite = true`, the list saved before is deleted before the new
list is written, so a write that fails partway, for example on a full disk, leaves the group with
neither list. A group that has the attribute `nstored` holds a trajectory, and `h5save` throws an
`ArgumentError` for it before it writes anything, also with `overwrite = true`, so an open
trajectory never writes into a group that holds a list. Deleting the old list does not shrink the
file, and HDF5 need not reuse its space, so repeated saves into one file can make it larger.

A variable index is written as its bounds, so `h5save` accepts an index that is an integer, a unit
range or a vector of consecutive integers, which reads back as a unit range. Any other index
throws an `ArgumentError` before anything is written, and so does the name of a variable, a
parameter or a per-particle parameter that is empty, `.` or contains `/`, because HDF5 reads such
a name as a path rather than as one link. A list, parameter or per-particle parameter
whose element type has no HDF5 datatype, such as `Any`, `Symbol` or `Vector{Float64}`, throws the
error of HDF5's `datatype` before anything is written. One whose element type HDF5 stores as a
compound type, such as `Rational{Int}`, a tuple or a named tuple, throws an `ArgumentError` before
anything is written, because it would read back as named tuples. A complex element type whose real
type is a number type of HDF5, such as `ComplexF64`, is written and reads back as itself;
`Complex{Rational{Int}}` throws.
"""
function h5save(h5::H5DataStore, p::ParticleList; path::AbstractString = "/",
        overwrite::Bool = false)
    bounds = _check_fixed(p)

    group = _create_group(h5, path)
    haskey(attributes(group), "nstored") && throw(ArgumentError(
        "the group \"$path\" holds a ParticleTrajectory, which h5save does not replace, also " *
        "not with overwrite = true"))
    objects = ("particles", "variables", "parameters", "particle_parameters", "species")
    overwrite || !any(name -> haskey(group, name), objects) ||
        throw(ArgumentError(
            "the group \"$path\" holds objects of a ParticleList; h5save replaces them only " *
            "with overwrite = true"))
    for name in objects
        haskey(group, name) && delete_object(group, name)
    end

    _write_fixed(group, p, bounds)
    # HDF5 writes only arrays with the strides of an `Array`, which a `BitMatrix` does not have
    group["particles"] = convert(Array, p.list)
end

# Check that `h5save` and `_write_fixed` can write `p.list`, the variables, parameters and
# per-particle parameters of `p`, before anything is written, and return the bounds of the
# variable indices.
function _check_fixed(p::ParticleList)
    close(datatype(p.list))
    T = eltype(p.list)
    _compound(T) && throw(ArgumentError(
        "h5save cannot write a ParticleList of element type $T, which HDF5 stores as a " *
        "compound type that reads back as named tuples"))
    bounds = map(_index_bounds, p.indices)
    foreach(_check_link_name, (keys(p.indices)..., keys(p.params)..., keys(p.pparams)...))
    foreach((n, x) -> _check_parameter("parameter", n, x), keys(p.params), values(p.params))
    foreach((n, x) -> _check_parameter("per-particle parameter", n, x), keys(p.pparams),
        values(p.pparams))
    return bounds
end

# Write the groups `variables`, `parameters`, `particle_parameters` and `species` of `p` into
# `group`; `bounds` comes from `_check_fixed(p)`. `h5save` and `ParticleTrajectory` share it.
function _write_fixed(group, p::ParticleList, bounds)
    vars = create_group(group, "variables")
    params = create_group(group, "parameters")

    for key in keys(bounds)
        vars[string(key)] = bounds[key]
    end

    for key in keys(p.params)
        x = p.params[key]
        # HDF5 writes only arrays with the strides of an `Array`
        params[string(key)] = x isa AbstractArray ? convert(Array, x) : x
    end

    pparams = create_group(group, "particle_parameters")
    for key in keys(p.pparams)
        pparams[string(key)] = convert(Array, p.pparams[key])
    end

    sgroup = create_group(group, "species")
    sgroup["name"] = [String(s.name) for s in p.species]
    # `map`, because a broadcast gives a `BitVector` for `Bool`, which HDF5 cannot write
    sgroup["charge"] = map(charge, p.species)
    sgroup["mass"] = map(mass, p.species)
    sgroup["index"] = convert(Vector{Int}, p.speciesindex)
    return nothing
end

# HDF5 writes a value by the datatype that `datatype` gives for it, and `datatype` throws for an
# element type that has none. It stores a struct type, other than a string, as a compound type
# and reads that back as named tuples; a complex number whose real type is no struct reads back
# as itself. `h5save` calls this before it writes anything.
function _check_parameter(kind::String, name::Symbol, x)
    close(datatype(x))
    T = x isa AbstractArray ? eltype(x) : typeof(x)
    _compound(T) && throw(ArgumentError(
        "h5save cannot write the $kind $name of element type $T, which HDF5 stores as a " *
        "compound type that reads back as named tuples"))
    return nothing
end

function _compound(T::Type)
    isstructtype(T) && !(T <: AbstractString) && !(T <: Complex && !isstructtype(real(T)))
end

# Each name is written as one link in its group, and HDF5 reads "/" in a link name as a path.
function _check_link_name(name::Symbol)
    s = String(name)
    (isempty(s) || s == "." || occursin('/', s)) && throw(ArgumentError(
        "h5save cannot write the name \"$s\" as one HDF5 link; a name must not be empty, " *
        "\".\" or contain \"/\""))
    return nothing
end

"""
    h5load(ParticleList, h5::H5DataStore; path = "/")

Read the list that [`h5save`](@ref) wrote to the group `path` of the HDF5 file or group `h5`. It
is [`ParticleList(h5, path)`](@ref ParticleList). This is a method of GeometricBase's `h5load`,
whose file-path form `h5load(ParticleList, fpath; path)` opens the file read-only and calls this
method.
"""
function h5load(::Type{ParticleList}, h5::H5DataStore; path::AbstractString = "/")
    ParticleList(h5, path)
end
