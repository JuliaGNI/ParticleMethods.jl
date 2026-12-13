
# The property names of a `Particle` or a `ParticleList` of type `T`: its field names, the
# variables and the parameters must all be distinct. `::Type{T}` makes the check specialise on `T`,
# so that it folds away; untyped, it allocates 64 bytes on every `pl[i]` of a list.
function _check_names(::Type{T}, views, params) where {T}
    (isdisjoint(fieldnames(T), keys(views)) && isdisjoint(fieldnames(T), keys(params)) &&
     isdisjoint(keys(views), keys(params))) || throw(ArgumentError(
        "the names of the variables and the parameters must be distinct and differ from " *
        "the field names $(fieldnames(T)), got $(keys(views)) and $(keys(params))"))
end

"""
    Particle(state; variables = NamedTuple(), parameters = NamedTuple())
    Particle(DT, len; variables = NamedTuple(), parameters = NamedTuple())

A particle with the state vector `state`, or a zero state of element type `DT` and length `len`.

`variables` maps names to indices or index ranges into `state`, and `parameters` maps names to
values. Each name is a property of the particle: `p.x` is a view into `state` for a variable `x`,
and the stored value for a parameter. The names must not repeat each other or the field names
`state`, `views` and `params`; a name that does throws an `ArgumentError`.

# Example

```julia
p = Particle(Float64, 7; variables = (x = 1:3, v = 4:6, w = 7))
p.x    # view(p.state, 1:3)
```
"""
struct Particle{T, ST <: AbstractVector{T}, VT <: NamedTuple, PT <: NamedTuple}
    state::ST
    views::VT
    params::PT

    function Particle(state, views, params)
        _check_names(Particle, views, params)
        new{eltype(state), typeof(state), typeof(views), typeof(params)}(state, views, params)
    end
end

function Particle(state; variables = NamedTuple(), parameters = NamedTuple())
    views = map(idx_range -> view(state, idx_range), variables)
    Particle(state, views, parameters)
end

function Particle(DT, len; kwargs...)
    Particle(zeros(DT, len); kwargs...)
end

function Base.:(==)(p1::Particle{T1, ST1}, p2::Particle{T2, ST2}) where {T1, T2, ST1, ST2}
    (
        T1 == T2 && ST1 == ST2
        && p1.state == p2.state
        && p1.views == p2.views
        && p1.params == p2.params)
end

@inline function Base.hasproperty(::Particle{T, ST, VT, PT}, s::Symbol) where {
        T, ST, VT, PT}
    hasfield(VT, s) || hasfield(PT, s) || hasfield(Particle, s)
end

@inline function Base.getproperty(p::Particle{T, ST, VT, PT}, s::Symbol) where {
        T, ST, VT, PT}
    if hasfield(VT, s)
        return getfield(p, :views)[s]
    elseif hasfield(PT, s)
        return getfield(p, :params)[s]
    else
        return getfield(p, s)
    end
end

function Base.propertynames(::Particle{T, ST, VT, PT}, private::Bool = false) where {
        T, ST, VT, PT}
    (fieldnames(VT)..., fieldnames(PT)..., fieldnames(Particle)...)
end
