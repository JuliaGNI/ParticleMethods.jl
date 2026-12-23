# Function barrier for the allocation assertions. It calls `f` once to warm it, then returns the
# minimum bytes allocated across `n` warm calls (default 5).
function min_allocated(n::Int, f::F, args...; kw...) where {F}
    f(args...; kw...)
    bytes = typemax(Int)
    for _ in 1:n
        bytes = min(bytes, @allocated f(args...; kw...))
    end
    return bytes
end
min_allocated(f::F, args...; kw...) where {F} = min_allocated(5, f, args...; kw...)

# The positive control: it allocates a new vector on every call, so `min_allocated` reads more
# than zero bytes for it.
_allocating(args...) = zeros(length(args))
