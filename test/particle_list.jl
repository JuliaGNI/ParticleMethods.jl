import GeometricBase
using HDF5
using ParticleMethods
using ParticleMethods: _sort_ntuple
using Random
using Test

Random.seed!(1234)

# test constructors
np = 10
nd = 6

vars = (x = 1:3, v = 4:6, z = 1:6)
params = (a = 1, b = 1.0)

pa = zeros(nd, np)
l1 = ParticleList(pa; variables = vars)
l2 = ParticleList(eltype(pa), np, nd; variables = vars)

@test l1.list == l2.list
@test l1.views == l2.views
@test l1.params == l2.params
@test l1.params === l2.params

# test the name checks
msg = r"^ArgumentError: the names of the variables and the parameters must be distinct"
@test_throws msg ParticleList(pa; variables = (x = 1:3, v = 4:6), parameters = (
    a = 1, x = 2))
@test_throws msg ParticleList(pa; variables = (x = 1:3, list = 4:6), parameters = (
    a = 1, b = 2))
@test_throws msg ParticleList(pa; variables = (x = 1:3, v = 4:6), parameters = (
    a = 1, list = 2))

# test getproperty
pa = rand(nd, np)
pl = ParticleList(pa; variables = vars, parameters = params)

# test list matrix
@test pl.list === pa

# test views
@test pl.x == view(pl.list, 1:3, :)
@test pl.v == view(pl.list, 4:6, :)
@test pl.z == view(pl.list, 1:6, :)

# test the particles
@test collect(eachparticle(pl)) ==
      [Particle(view(pa, :, i); variables = _sort_ntuple(vars), parameters = params)
       for i in axes(pa, 2)]

# test variable views
@test pl.variables.x == [view(pa, 1:3, i) for i in axes(pa, 2)]
@test pl.variables.v == [view(pa, 4:6, i) for i in axes(pa, 2)]
@test pl.variables.z == [view(pa, 1:6, i) for i in axes(pa, 2)]

# test parameters
@test pl.a == params.a
@test pl.b == params.b

# test array interface
@test eltype(pl) == eltype(pa)
@test length(pl) == np
@test size(pl) == (nd, np)

# test getindex methods
@test pl[1] == first(eachparticle(pl))
@test pl[1, 1] == pl.list[1, 1] == pa[1, 1]
@test pl[1, :] == pl.list[1, :] == pa[1, :]
@test pl[:, 1] == pl.list[:, 1] == pa[:, 1]

# test setindex methods
# .
# .
# .

# test iterate methods
@test eachindex(pl) == 1:np

i = 0
for p in pl
    global i += 1
    @test p == pl[i]
end

# test HDF5 methods
plh5 = mktempdir() do dir
    h5file = joinpath(dir, "particles.h5")
    h5open(h5file, "w") do file
        ParticleMethods.h5save(file, pl)
    end
    ParticleList(h5file)
end

@test plh5.indices == pl.indices
@test plh5.params == pl.params

@test plh5.x == pl.x
@test plh5.v == pl.v
@test plh5.z == pl.z

@test plh5[1] == pl[1]
@test plh5[1, 1] == pl[1, 1]
@test plh5[1, :] == pl[1, :]
@test plh5[:, 1] == pl[:, 1]

# The barrier `min_allocated` and the positive control `_allocating`. Every allocation assertion
# below runs only where `Base.JLOptions().code_coverage == 0`, so a run with code coverage skips
# it.
include("helpers/allocations.jl")

_chargeweight(pl, i) = chargeweights(pl)[1, i]
_defaultlist(z) = ParticleList(z; variables = (x = 1, v = 2, w = 3))

# the species table, the per-particle index, and the accessors
@testset "species table and accessors ($T)" for T in (Float32, Float64)
    np = 5
    nd = 3
    vars = (x = 1, v = 2, w = 3)
    z = rand(T, nd, np)
    specieslist = [Species(:e, -1, T(0.5)), Species(:i, 2, 4)]
    speciesindex = [1, 2, 1, 2, 2]
    pl = ParticleList(z; variables = vars, species = specieslist, speciesindex = speciesindex)

    # the table is converted to the element type of the list, and the index stays `Int`
    @test pl.species isa Vector{Species{T}}
    @test pl.speciesindex isa Vector{Int}
    @test pl.speciesindex == speciesindex

    # every particle reads its own charge, mass and species
    @test [charge(pl, i) for i in 1:np] == T[-1, 2, -1, 2, 2]
    @test [mass(pl, i) for i in 1:np] == T[T(0.5), 4, T(0.5), 4, 4]
    @test [species(pl, i).name for i in 1:np] == [:e, :i, :e, :i, :i]
    @test charge(pl, 1) isa T
    @test mass(pl, 1) isa T
    @test species(pl, 1) isa Species{T}

    # the accessors infer, and allocate nothing after a warm call
    @test @inferred(charge(pl, 1)) == T(-1)
    @test @inferred(mass(pl, 1)) == T(0.5)
    @test @inferred(species(pl, 1)) == Species(:e, -1, T(0.5))
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(charge, pl, 1) == 0
        @test min_allocated(mass, pl, 1) == 0
        @test min_allocated(species, pl, 1) == 0
        @test min_allocated(_allocating, pl, 1) > 0
    end

    # an `Int32` index works, on the accessors and in the keyword
    @test charge(pl, Int32(2)) == charge(pl, 2)
    @test mass(pl, Int32(2)) == mass(pl, 2)
    @test species(pl, Int32(2)) === species(pl, 2)
    @test ParticleList(z; variables = vars, species = specieslist,
        speciesindex = Int32[1, 2, 1, 2, 2]) == pl

    # the list copies an `Int` index and a table of the element type, so a later write to the
    # caller's vectors leaves it valid; another type is converted
    idx = copy(speciesindex)
    tbl = Species{T}.(specieslist)
    pli = ParticleList(z; variables = vars, species = tbl, speciesindex = idx)
    @test pli.speciesindex !== idx
    @test pli.species !== tbl
    @test pli.speciesindex isa Vector{Int}
    idx[2] = 5
    pop!(tbl)
    @test pli.speciesindex == speciesindex
    @test length(pli.species) == 2
    @test charge(pli, 2) == T(2)
    @test ParticleList(z; variables = vars, species = specieslist,
        speciesindex = Int32.(speciesindex)).speciesindex isa Vector{Int}

    # construction throws in four cases; the range is checked on both sides
    @test_throws r"^ArgumentError: speciesindex has length 4, expected 5" ParticleList(z;
        variables = vars, species = specieslist, speciesindex = [1, 2, 1, 2])
    # a range is immutable and stored as given; it must be indexed from 1, as the accessors read
    # `speciesindex[i]`
    @test_throws r"^ArgumentError: speciesindex is indexed from 2, expected 1" ParticleList(
        z[:, 1:1]; variables = vars, species = specieslist,
        speciesindex = Base.IdentityUnitRange(2:2))
    outside = r"^ArgumentError: speciesindex lies outside 1:2$"
    @test_throws outside ParticleList(z; variables = vars, species = specieslist,
        speciesindex = [1, 2, 3, 1, 2])
    @test_throws outside ParticleList(z; variables = vars, species = specieslist,
        speciesindex = [1, 2, 1, 2, 0])
    @test_throws r"^ArgumentError: a ParticleList with 2 species needs an explicit speciesindex" ParticleList(
        z; variables = vars, species = specieslist)

    # equality compares the species table and the index
    @test ParticleList(z; variables = vars, species = specieslist,
        speciesindex = speciesindex) == pl
    @test ParticleList(z; variables = vars,
        species = [Species(:e, -1, T(0.5)), Species(:i, 3, 4)],
        speciesindex = speciesindex) != pl
    @test ParticleList(z; variables = vars, species = specieslist,
        speciesindex = [2, 1, 1, 2, 2]) != pl

    # a list built without a species holds one species, with charge and mass one
    pld = ParticleList(z; variables = vars)
    @test pld.species == [Species(:default, one(T), one(T))]
    @test pld.speciesindex == ones(Int, np)
    # ... and stores no index per particle: a list of 2000 particles allocates what one of 1000
    # does, where a stored index would add 8000 bytes
    if Base.JLOptions().code_coverage == 0
        @test abs(min_allocated(_defaultlist, zeros(T, nd, 2000)) -
                  min_allocated(_defaultlist, zeros(T, nd, 1000))) <= 64
    end
    @test charge(pld, 1) == one(T)
    @test mass(pld, 1) == one(T)
    @test species(pld, 1).name === :default
    @test vec(collect(chargeweights(pld))) == collect(pld.w)
    # the index of one species is read-only, as any other index would lie outside the table
    @test_throws r"^CanonicalIndexError: setindex! not defined" pld.speciesindex[1] = 2

    # an empty species table with np ≥ 1 throws through the out-of-range check
    @test_throws r"^ArgumentError: speciesindex lies outside 1:0$" ParticleList(z;
        variables = vars, species = Species[])

    # an empty list builds, with and without a species
    z0 = rand(T, nd, 0)
    @test length(ParticleList(z0; variables = vars, species = Species[])) == 0
    @test length(ParticleList(z0; variables = vars)) == 0

    # the conversion to the list's element type re-checks the mass
    if T === Float32
        @test_throws r"^ArgumentError: the mass of species n must be positive, got 0.0" ParticleList(
            z; variables = vars, species = [Species(:n, 1.0, 1e-50)],
            speciesindex = ones(Int, np))
    end
end

# the charge-weighted weights, and a deposit that uses them
@testset "chargeweights" begin
    np = 5
    x = [0.4, 0.6, 1.4, 1.6, 1.9]
    v = zeros(np)
    w = [0.25, 0.5, 1.0, 2.0, 4.0]
    specieslist = [Species(:e, -1, 0.5), Species(:i, 2, 4)]
    speciesindex = [1, 2, 1, 2, 2]
    pl = ParticleList(x, v, w; species = specieslist, speciesindex = speciesindex)

    cw = chargeweights(pl)
    @test cw isa AbstractMatrix{Float64}
    @test size(cw) == (1, np)
    # q_i · w_i by hand: (−1)(0.25), (2)(0.5), (−1)(1.0), (2)(2.0), (2)(4.0)
    @test collect(cw) == [-0.25 1.0 -1.0 4.0 8.0]
    @test @inferred(chargeweights(pl)[1, 1]) == -0.25
    @test cw[1, Int32(2)] == 1.0
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(_chargeweight, pl, 1) == 0
        @test min_allocated(_allocating, pl, 1) > 0
    end
    @test_throws r"^BoundsError: attempt to access 1×5 .*ChargeWeights.* at index \[2, 1\]$" cw[2, 1]

    # a scalar `w` row and a one-row range agree, on one matrix
    z = vcat(x', v', w')
    pl_int = ParticleList(z; variables = (x = 1, v = 2, w = 3), species = specieslist,
        speciesindex = speciesindex)
    pl_rng = ParticleList(z; variables = (x = 1, v = 2, w = 3:3), species = specieslist,
        speciesindex = speciesindex)
    @test collect(chargeweights(pl_int)) ==
          collect(chargeweights(pl_rng)) == [-0.25 1.0 -1.0 4.0 8.0]

    # `w` spanning two rows, and a list without `w`
    z4 = vcat(x', v', w', w')
    @test_throws r"^ArgumentError: the variable w of the ParticleList spans 2 rows, expected one" chargeweights(ParticleList(
        z4; variables = (x = 1, v = 2, w = 3:4),
        species = specieslist, speciesindex = speciesindex))
    @test_throws r"^ArgumentError: the ParticleList has no variable or per-particle parameter w$" chargeweights(ParticleList(
        z; variables = (x = 1, v = 2), species = specieslist, speciesindex = speciesindex))

    # the deposit weights each particle by q·w, onto its nearest grid point
    grid = [0.5, 1.5]
    deposit = zeros(2)
    for i in 1:np
        j = argmin(abs.(grid .- pl.list[1, i]))
        deposit[j] += cw[1, i]
    end
    # cell 1: (−1)(0.25) + (2)(0.5) = 0.75;  cell 2: (−1)(1.0) + (2)(2.0) + (2)(4.0) = 11.0
    @test deposit == [0.75, 11.0]
end

# the species table and the index survive the HDF5 round trip
@testset "HDF5 round trip of the species table ($T)" for T in (Float32, Float64)
    np = 5
    nd = 3
    vars = (x = 1, v = 2, w = 3)
    z = rand(T, nd, np)
    specieslist = [Species(:e, -1, T(0.5)), Species(:i, 2, 4)]
    speciesindex = [1, 2, 1, 2, 2]
    pl = ParticleList(z; variables = vars, species = specieslist, speciesindex = speciesindex)

    mktempdir() do dir
        f = joinpath(dir, "species.h5")
        h5open(f, "w") do file
            ParticleMethods.h5save(file, pl)
        end
        @test ParticleList(f) == pl

        # the datasets are written in the element type of the list, `index` as `Int`
        h5open(f, "r") do file
            @test eltype(read(file["species/charge"])) === T
            @test eltype(read(file["species/mass"])) === T
            @test eltype(read(file["species/index"])) === Int
            @test read(file["species/name"]) isa Vector{String}
        end
    end
end

# HDF5 writes neither a `BitVector`, which a broadcast over the species of a list of Bool gives,
# nor a `BitMatrix` list, which has no strides of an `Array`
@testset "HDF5 round trip of a list of Bool" begin
    for list in (Bool[1 0 1 1; 0 1 1 0], BitMatrix(Bool[1 0 1 1; 0 1 1 0]))
        pl = ParticleList(list; variables = (x = 1, v = 2),
            species = [Species(:a, false, true), Species(:b, true, true)],
            speciesindex = [1, 2, 2, 1])
        mktempdir() do dir
            f = joinpath(dir, "bool.h5")
            h5open(f, "w") do file
                ParticleMethods.h5save(file, pl)
            end
            back = ParticleList(f)
            @test back.list == list
            @test back.list isa Matrix{Bool}
            @test back.indices == pl.indices
            @test back.species == pl.species
            @test back.speciesindex == pl.speciesindex
            h5open(f, "r") do file
                @test read(file["species/charge"]) == [false, true]
                @test read(file["species/charge"]) isa Vector{Bool}
                @test read(file["species/mass"]) == [true, true]
                @test read(file["species/mass"]) isa Vector{Bool}
            end
        end
    end
end

# a file whose species group is gone loads with the default species
@testset "a file without a species group loads with the default" begin
    np = 5
    z = rand(3, np)
    vars = (x = 1, v = 2, w = 3)
    pl = ParticleList(
        z; variables = vars, species = [Species(:e, -1, 0.5), Species(:i, 2, 4)],
        speciesindex = [1, 2, 1, 2, 2])

    mktempdir() do dir
        f = joinpath(dir, "stripped.h5")
        h5open(f, "w") do file
            ParticleMethods.h5save(file, pl)
        end
        h5open(f, "r+") do file
            delete_object(file, "species")
        end
        @test ParticleList(f) == ParticleList(z; variables = vars)
    end
end

# the species group is written under `path`, beside `particles`
@testset "the species group follows path" begin
    np = 5
    z = rand(3, np)
    vars = (x = 1, v = 2, w = 3)
    plA = ParticleList(
        z; variables = vars, species = [Species(:e, -1, 0.5), Species(:i, 2, 4)],
        speciesindex = [1, 2, 1, 2, 2])
    plB = ParticleList(
        z; variables = vars, species = [Species(:p, 3, 7), Species(:q, -4, 2)],
        speciesindex = [2, 1, 2, 1, 2])

    mktempdir() do dir
        f = joinpath(dir, "nested.h5")
        h5open(f, "w") do file
            ParticleMethods.h5save(file, plA; path = "a")
            ParticleMethods.h5save(file, plB; path = "b")
        end
        @test ParticleList(f, "a") == plA
        @test ParticleList(f, "b") == plB

        # a nested species group stripped from one path leaves the other alone
        h5open(f, "r+") do file
            delete_object(file, "a/species")
        end
        @test ParticleList(f, "a") == ParticleList(z; variables = vars)
        @test ParticleList(f, "b") == plB
    end
end

# the list's methods extend GeometricBase's functions, so its file-path forms read and write a list
@testset "h5save and h5load are GeometricBase's generics" begin
    @test ParticleMethods.h5save === GeometricBase.h5save
    @test ParticleMethods.h5load === GeometricBase.h5load

    @testset "file-path round trip ($T)" for T in (Float32, Float64)
        pl = ParticleList(
            T[1 2 3 4; 5 6 7 8; 9 10 11 12]; variables = (x = 1, v = 2, w = 3),
            parameters = (a = 2.0,), species = [Species(:e, -1, T(0.5)), Species(:i, 2, 4)],
            speciesindex = [1, 2, 2, 1])
        mktempdir() do dir
            f = joinpath(dir, "generic.h5")
            GeometricBase.h5save(f, pl)
            loaded = GeometricBase.h5load(ParticleList, f)
            @test loaded == pl
            @test eltype(loaded) === T
        end
    end
end

# a save into a group that holds a list, or one object of a list, needs overwrite = true
@testset "a second h5save does not overwrite" begin
    pl1 = ParticleList(rand(3, 4); variables = (x = 1, v = 2, w = 3), parameters = (a = 1,))
    pl2 = ParticleList(
        rand(4, 5); variables = (x = 1:2, w = 4), parameters = (b = 2.0,),
        species = [Species(:e, -1, 0.5), Species(:i, 1, 4.0)],
        speciesindex = [1, 2, 2, 1, 2])
    refuses(path) = Regex("^ArgumentError: the group \"$path\" holds objects of a " *
                          "ParticleList; h5save replaces them only with overwrite = true")

    mktempdir() do dir
        f = joinpath(dir, "once.h5")
        h5open(f, "w") do file
            # a second save throws before it writes, and the first list stays
            create_group(file, "a")
            file["a"]["extra"] = [1, 2, 3]
            ParticleMethods.h5save(file, pl1; path = "/a")
            @test_throws refuses("/a") ParticleMethods.h5save(file, pl2; path = "/a")
            @test ParticleList(file, "/a") == pl1

            # each one remaining object of a list is enough to refuse
            objects = (
                "particles", "variables", "parameters", "particle_parameters", "species")
            for keep in objects
                g = "/b_$keep"
                ParticleMethods.h5save(file, pl1; path = g)
                for name in objects
                    name == keep || HDF5.delete_object(file[g], name)
                end
                @test_throws refuses(g) ParticleMethods.h5save(file, pl2; path = g)
                @test keys(file[g]) == [keep]
            end

            # overwrite = true replaces the list and keeps the other objects
            ParticleMethods.h5save(file, pl2; path = "/a", overwrite = true)
            @test ParticleList(file, "/a") == pl2
            @test read(file["a"]["extra"]) == [1, 2, 3]

            # a group that holds other objects only takes a list without the keyword
            create_group(file, "c")
            file["c"]["extra"] = [4, 5]
            ParticleMethods.h5save(file, pl1; path = "/c")
            @test ParticleList(file, "/c") == pl1
            @test read(file["c"]["extra"]) == [4, 5]

            # overwrite = true on a new group writes, as without the keyword
            ParticleMethods.h5save(file, pl1; path = "/e", overwrite = true)
            @test ParticleList(file, "/e") == pl1

            # overwrite takes a Bool only, and a call that throws on it writes nothing
            @test_throws r"^TypeError: .*Int64" ParticleMethods.h5save(
                file, pl1; path = "/d", overwrite = Int64(1))
            @test !haskey(file, "d")
        end
    end
end

# a file that the h5save of ParticleMethods v0.2.0 wrote, described in test/fixtures/README.md
@testset "a file of version 0.2.0 loads" begin
    pl = ParticleList(Float64[10i + j for i in 1:7, j in 1:5];
        variables = (x = 1:3, v = 4:6, z = 1:6, w = 7),
        parameters = (b = 2.5, a = [1, 2]),
        species = [Species(:e, -1, 1), Species(:i, 1, 1836)],
        speciesindex = [1, 2, 1, 2, 1])
    mktempdir() do dir
        f = joinpath(dir, "particle_list_v0.2.0.h5")
        cp(joinpath(@__DIR__, "fixtures", "particle_list_v0.2.0.h5"), f)
        for loaded in (ParticleList(f), GeometricBase.h5load(ParticleList, f))
            @test loaded == pl
            @test loaded.indices.w === 7
            @test keys(loaded.params) == (:a, :b)
            @test loaded.params == (a = [1, 2], b = 2.5)
        end
    end
end

# One barrier per property name: a name passed at run time does not constant-propagate, so each
# barrier holds its name as a literal.
_getx(pl) = pl.x
_geta(pl) = pl.a
_getlist(pl) = pl.list
_getindices(pl) = pl.indices
_hasx(pl) = hasproperty(pl, :x)
_hasa(pl) = hasproperty(pl, :a)
_haslist(pl) = hasproperty(pl, :list)
_hasnone(pl) = hasproperty(pl, :none)

_getparticle(pl, i) = pl[i]
_getelement(pl, i, j) = pl[i, j]
_setparticle!(pl, p, i) = setindex!(pl, p, i)
_setelement!(pl, v, i, j) = setindex!(pl, v, i, j)
# the colon is a literal here: a `Colon()` passed through the barrier reads 32 B on Julia 1.13
_setcolumn!(pl, X, j) = setindex!(pl, X, :, j)

# `iterate` returns a `Union` with `Nothing`, and a barrier that returns it boxes it: 208 B for
# the list below on Julia 1.13; these barriers consume the result and return the state, or 0 at
# the end of the iteration.
_firststate(pl) = (r = iterate(pl); r === nothing ? 0 : r[2])
_nextstate(pl, s) = (r = iterate(pl, s); r === nothing ? 0 : r[2])

# a loop over the particles builds each one on demand, and allocates nothing
function _sumfirst(pl)
    s = zero(eltype(pl))
    for p in pl
        s += p.x[1]
    end
    return s
end

# the accessors, the scalar indexing, the column assignment and the iteration of a list
@testset "accessors, indexing and iteration ($T)" for T in (Float32, Float64)
    np = 4
    nd = 4
    vars = (x = 1:2, v = 3, w = 4)
    params = (a = 1, b = T(2))
    z = rand(T, nd, np)
    pl = ParticleList(z; variables = vars, parameters = params)
    pl0 = ParticleList(rand(T, nd, 0); variables = vars, parameters = params)
    p = pl[2]
    # particles of the same layout: one of another list, and one on a vector with the names in
    # another order
    q = ParticleList(ones(T, nd, 1); variables = vars, parameters = params)[1]
    r = Particle(ones(T, nd); variables = (w = 4, v = 3, x = 1:2))
    # ... and one on a range, whose views by a range are ranges
    rs = Particle(range(one(T), T(nd); length = nd); variables = vars)
    X = rand(T, nd)

    # properties: a variable, a parameter and two field names
    @test @inferred(_getx(pl)) == view(z, 1:2, :)
    @test @inferred(_geta(pl)) === 1
    @test @inferred(_getlist(pl)) === z
    @test @inferred(_getindices(pl)) === getfield(pl, :indices)
    @test @inferred(_hasx(pl)) === true
    @test @inferred(_hasa(pl)) === true
    @test @inferred(_haslist(pl)) === true
    @test @inferred(_hasnone(pl)) === false

    # scalar indexing, scalar assignment and column assignment
    @test @inferred(_getparticle(pl, 2)) == p
    @test @inferred(_getelement(pl, 3, 2)) === z[3, 2]
    @test @inferred(_setparticle!(pl, p, 2)) === pl
    @test @inferred(_setparticle!(pl, q, 1)) === pl
    @test z[:, 1] == ones(T, nd)
    @test @inferred(_setparticle!(pl, rs, 1)) === pl
    @test z[:, 1] == 1:nd
    @test @inferred(_setparticle!(pl, r, 1)) === pl
    @test @inferred(_setelement!(pl, T(7), 3, 2)) === z
    @test z[3, 2] === T(7)
    @test @inferred(_setcolumn!(pl, X, 2)) === z
    @test z[:, 2] == X

    # the array interface, on a list of np particles and on an empty list
    @test @inferred(length(pl)) === np
    @test @inferred(length(pl0)) === 0
    @test @inferred(size(pl)) === (nd, np)
    @test @inferred(eachindex(pl)) === Base.OneTo(np)
    @test @inferred(eachindex(pl0)) === Base.OneTo(0)
    @test @inferred(eltype(pl)) === T
    @test collect(@inferred(eachparticle(pl))) == [pl[i] for i in 1:np]
    @test isempty(collect(eachparticle(pl0)))
    @test isapprox(@inferred(_sumfirst(pl)), sum(z[1, :]); rtol = 8 * eps(T))

    # iteration: the first call, a call with the state the first returned, the end, and an empty
    # list
    s = iterate(pl)[2]
    @test @inferred(Nothing, iterate(pl)) == (pl[1], 2)
    @test @inferred(Nothing, iterate(pl, s)) == (pl[2], 3)
    @test @inferred(Nothing, iterate(pl, np + 1)) === nothing
    @test @inferred(Nothing, iterate(pl0)) === nothing
    @test _firststate(pl) == 2
    @test _nextstate(pl, s) == 3
    @test _nextstate(pl, np + 1) == 0
    @test _firststate(pl0) == 0

    if Base.JLOptions().code_coverage == 0
        @test min_allocated(_getx, pl) == 0
        @test min_allocated(_geta, pl) == 0
        @test min_allocated(_getlist, pl) == 0
        @test min_allocated(_getindices, pl) == 0
        @test min_allocated(_hasx, pl) == 0
        @test min_allocated(_hasa, pl) == 0
        @test min_allocated(_haslist, pl) == 0
        @test min_allocated(_hasnone, pl) == 0

        @test min_allocated(_getparticle, pl, 2) == 0
        @test min_allocated(_getelement, pl, 3, 2) == 0
        @test min_allocated(_setparticle!, pl, p, 2) == 0
        @test min_allocated(_setparticle!, pl, q, 1) == 0
        @test min_allocated(_setparticle!, pl, r, 1) == 0
        @test min_allocated(_setparticle!, pl, rs, 1) == 0
        @test min_allocated(_setelement!, pl, T(7), 3, 2) == 0
        @test min_allocated(_setcolumn!, pl, X, 2) == 0

        @test min_allocated(length, pl) == 0
        @test min_allocated(length, pl0) == 0
        @test min_allocated(size, pl) == 0
        @test min_allocated(eachindex, pl) == 0
        @test min_allocated(eachindex, pl0) == 0
        @test min_allocated(eltype, pl) == 0
        @test min_allocated(eachparticle, pl) == 0
        @test min_allocated(_sumfirst, pl) == 0

        @test min_allocated(_firststate, pl) == 0
        @test min_allocated(_nextstate, pl, s) == 0
        @test min_allocated(_nextstate, pl, np + 1) == 0
        @test min_allocated(_firststate, pl0) == 0

        # the positive control, at each arity above
        @test min_allocated(_allocating, pl) > 0
        @test min_allocated(_allocating, pl, 2) > 0
        @test min_allocated(_allocating, pl, 3, 2) > 0
        @test min_allocated(_allocating, pl, T(7), 3, 2) > 0
    end
end

_getw(pl, i) = pl[i].w
_getb(pl, i) = pl[i].b

# a quantity of each particle that does not change in time, stored once beside the matrix
@testset "per-particle parameters" for T in (Float32, Float64)
    vars = (x = 1, v = 2)
    S = T === Float64 ? Float32 : Float64

    # the accessors of the list
    w = T[1 2 3 4]
    pl = ParticleList(zeros(T, 2, 4); variables = vars, particle_parameters = (w = w,))
    @test hasproperty(pl, :w)
    @test :w in propertynames(pl)
    @test :pparams in propertynames(pl)
    @test pl.w === w
    @test size(pl) == (2, 4)
    @test length(pl) == 4
    @test pl.pparams == (w = w,)
    # the stacking constructor keeps `w` a variable, and passes the keyword on
    plx = ParticleList(T[1, 2], T[3, 4], T[5, 6]; particle_parameters = (k = [7, 8],))
    @test plx.indices.w == 3:3
    @test plx.k == [7, 8]
    @test ParticleList(T, 2, 3; variables = vars, particle_parameters = (k = [7, 8],)).k ==
          [7, 8]

    # the slice of each particle, a view along the last axis
    @test pl[2].w == T[2]
    @test size(pl[2].w) == (1,)
    @test hasproperty(pl[2], :w)
    pl2 = ParticleList(zeros(T, 2, 4); variables = vars,
        particle_parameters = (w = T[1, 2, 3, 4], b = T[1 2 3 4; 5 6 7 8]))
    @test keys(pl2.pparams) == (:b, :w)
    @test pl2[2].w[] == 2
    @test size(pl2[2].w) == ()
    @test pl2[2].b == T[2, 6]
    @test pl2[4].b == T[4, 8]
    @test @inferred(_getb(pl2, 3)) == T[3, 7]
    pl[2].w[1] = 9
    @test pl.w[1, 2] == 9
    @test w[1, 2] == 9
    # a list-wide parameter reaches every particle whole, beside the slices
    pla = ParticleList(zeros(T, 2, 3); variables = vars, parameters = (a = [1, 2, 3],),
        particle_parameters = (c = T[4, 5, 6],))
    @test pla[1].a == [1, 2, 3]
    @test pla[3].c[] == 6

    # a value that is not an array of np particles throws, and the right shapes build
    z = zeros(T, 2, 4)
    build(a) = ParticleList(z; variables = vars, particle_parameters = (w = a,))
    @test_throws r"^ArgumentError: the per-particle parameter w is not an array" build(1.0)
    @test_throws r"^ArgumentError: the per-particle parameter w has no axis" build(fill(1.0))
    lastaxis = r"^ArgumentError: the last axis of the per-particle parameter w has length 3, expected 4"
    @test_throws lastaxis build(ones(3))
    @test_throws lastaxis build(ones(4, 3))
    @test_throws r"^ArgumentError: the per-particle parameter w is indexed from \(0,\), expected 1" build(Base.IdentityUnitRange(0:3))
    @test build(ones(4)).w == ones(4)
    @test build(ones(2, 4)).w == ones(2, 4)

    # a name that repeats a variable, a list-wide parameter or a field name throws
    distinct = r"^ArgumentError: the names of the variables and the parameters must be distinct"
    @test_throws distinct ParticleList(z; variables = vars, particle_parameters = (x = ones(4),))
    @test_throws distinct ParticleList(z; variables = vars, particle_parameters = (list = ones(4),))
    @test_throws distinct ParticleList(z; variables = vars, particle_parameters = (state = ones(4),))
    @test_throws distinct ParticleList(z; variables = vars,
        particle_parameters = (pparams = ones(4),))
    @test_throws r"^ArgumentError: the names of the parameters and the per-particle parameters must be distinct" ParticleList(
        z; variables = vars, parameters = (a = 1,), particle_parameters = (a = ones(4),))

    # the array is stored, not copied, with its own element type
    wS = S[1 2 3 4]
    k = [1, 2, 3, 4]
    bits = [true, false, true, false]
    plk = ParticleList(z; variables = vars, particle_parameters = (w = wS, k = k, f = bits))
    @test eltype(plk.w) == S
    @test eltype(plk.k) == Int
    @test plk.f === bits
    @test plk[3].k[] === 3
    wS[1, 3] = 7
    @test plk.w[1, 3] == 7
    @test plk[3].w == S[7]
    # NaN and Inf are stored and returned as given
    pln = ParticleList(zeros(T, 2, 2); variables = vars, particle_parameters = (w = T[
                                                                                    NaN Inf
                                                                                    ],))
    @test isnan(pln[1].w[1])
    @test pln[2].w[1] == T(Inf)

    # an empty list, and a list of one particle
    pl0 = ParticleList(zeros(T, 2, 0); variables = vars, particle_parameters = (w = zeros(T, 1, 0),))
    @test length(pl0) == 0
    @test size(pl0.w) == (1, 0)
    pl1 = ParticleList(zeros(T, 2, 1); variables = vars, particle_parameters = (w = T[5;;],))
    @test pl1[1].w == T[5]
    @test_throws r"^ArgumentError: the last axis of the per-particle parameter w has length 1, expected 0" ParticleList(
        zeros(T, 2, 0); variables = vars, particle_parameters = (w = zeros(T, 1, 1),))

    # equality compares the per-particle parameters
    m = rand(T, 2, 2)
    @test ParticleList(m; variables = vars, particle_parameters = (w = T[1 2],)) !=
          ParticleList(m; variables = vars, particle_parameters = (w = T[1 3],))
    @test ParticleList(m; variables = vars, particle_parameters = (w = T[1 2],)) ==
          ParticleList(m; variables = vars, particle_parameters = (w = T[1 2],))
    @test ParticleList(m; variables = vars, particle_parameters = (w = T[1 2],)) !=
          ParticleList(m; variables = vars)

    # a particle allocates nothing, with a matrix and with a vector parameter
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(getindex, pl, 2) == 0
        @test min_allocated(_getw, pl, 2) == 0
        @test min_allocated(getindex, pl2, 2) == 0
        @test min_allocated(_getw, pl2, 2) == 0
        @test min_allocated(_getb, pl2, 2) == 0
        @test min_allocated(_allocating, pl, 2) > 0
    end

    # assignment copies the state of the particle and its per-particle parameters, and not its
    # list-wide parameters
    plA = ParticleList(rand(T, 2, 4); variables = vars, parameters = (a = 1,),
        particle_parameters = (w = T[1 2 3 4],))
    plB = ParticleList(rand(T, 2, 4); variables = vars, parameters = (a = 2,),
        particle_parameters = (w = T[5 6 7 8],))
    plA[1] = plB[1]
    @test plA.list[:, 1] == plB.list[:, 1]
    @test plA.w == T[5 2 3 4]
    @test plA.a == 1
    # a reorder by assignment keeps each weight and each column of b with its particle
    plr = ParticleList(T[1 2 3; 10 20 30]; variables = vars,
        particle_parameters = (w = T[4, 5, 6], b = T[1 2 3; 7 8 9]))
    held = [Particle(copy(plr[j].state); variables = plr.indices,
                parameters = (w = copy(plr[j].w), b = copy(plr[j].b))) for j in (3, 1, 2)]
    for (i, p) in enumerate(held)
        plr[i] = p
    end
    @test plr.list == T[3 1 2; 30 10 20]
    @test plr.w == T[6, 4, 5]
    @test plr.b == T[3 1 2; 9 7 8]
    # a scalar fills the zero-dimensional slice of a vector parameter
    plr[1] = Particle(T[0, 0]; variables = vars, parameters = (w = T(-1), b = T[-2, -3]))
    @test plr.w[1] == -1
    @test plr.b[:, 1] == T[-2, -3]
    # assigning a particle of the list to itself changes nothing
    plr[2] = plr[2]
    @test plr.list[:, 2] == T[1, 10]
    @test plr.w[2] == 4
    # a value that shares memory with the column, or with the slice of another parameter, is
    # read before anything is written
    zs = T[1 2; 3 4]
    pls = ParticleList(zs; variables = vars, particle_parameters = (w = T[5, 6],))
    pls[1] = Particle(T[7, 8]; variables = vars, parameters = (w = view(zs, 1, 1),))
    @test pls.list[:, 1] == T[7, 8]
    @test pls.w[1] == 1
    plb = ParticleList(zeros(T, 2, 2); variables = vars,
        particle_parameters = (b = T[1 2], w = T[5, 6]))
    plb[1] = Particle(T[0, 0]; variables = vars,
        parameters = (b = T[9], w = view(plb.b, 1, 1)))
    @test plb.b == T[9 2]
    @test plb.w[1] == 1
    # a missing per-particle parameter or another size throws before anything is copied
    before = (copy(plr.list), copy(plr.w), copy(plr.b))
    @test_throws r"^ArgumentError: the particle, with the parameters \(:w,\), lacks a per-particle parameter of the list, \(:b, :w\)" setindex!(
        plr, Particle(T[7, 7]; variables = vars, parameters = (w = T(7),)), 3)
    @test_throws r"^DimensionMismatch: the per-particle parameters of the particle have the sizes \(b = \(3,\), w = \(\)\), expected \(b = \(2,\), w = \(\)\)" setindex!(
        plr, Particle(T[7, 7]; variables = vars, parameters = (w = T(7), b = T[7, 7, 7])), 3)
    @test (plr.list, plr.w, plr.b) == before
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(_setparticle!, plr, plr[1], 3) == 0
        @test min_allocated(_setparticle!, plr, plr[3], 3) == 0
    end

    # the charge-weighted weights read a parameter weight, as a vector or as a row
    specieslist = [Species(:e, -1, T(0.5)), Species(:i, 2, 4)]
    speciesindex = [1, 2, 2]
    weighted(w) = ParticleList(
        zeros(T, 2, 3); variables = vars, particle_parameters = (w = w,),
        species = specieslist, speciesindex = speciesindex)
    for wc in (T[1 2 3], T[1, 2, 3])
        plc = weighted(wc)
        cw = chargeweights(plc)
        @test collect(cw) == T[-1 4 6]
        @test eltype(cw) === T
        @test size(cw) == (1, 3)
        @test @inferred(_chargeweight(plc, 2)) === T(4)
        if Base.JLOptions().code_coverage == 0
            @test min_allocated(_chargeweight, plc, 2) == 0
        end
    end
    # a weight of another element type gives the promoted type
    @test eltype(chargeweights(weighted(S[1 2 3]))) === promote_type(T, S)
    @test collect(chargeweights(weighted(S[1 2 3]))) == [-1 4 6]
    # an element has the element type of the matrix, for a weight of each type
    for wt in (S[1 2 3], [1, 2, 3], [true, false, true])
        cwt = chargeweights(weighted(wt))
        @test typeof(cwt[1, 2]) === eltype(cwt)
    end
    @test_throws r"^ArgumentError: the per-particle parameter w of the ParticleList has size \(2, 3\), expected a vector or a 1 × 3 matrix" chargeweights(weighted(ones(
        T, 2, 3)))
    @test_throws r"^ArgumentError: the per-particle parameter w of the ParticleList has size \(1, 1, 3\), expected a vector or a 1 × 3 matrix" chargeweights(weighted(ones(
        T, 1, 1, 3)))
    # a list-wide parameter w is not a weight per particle
    @test_throws r"^ArgumentError: the ParticleList has no variable or per-particle parameter w$" chargeweights(ParticleList(
        zeros(T, 2, 3); variables = vars, parameters = (w = T(1),)))

    # the HDF5 round trip keeps the per-particle parameters, their sizes and element types
    plh = ParticleList(rand(T, 2, 4); variables = vars, parameters = (a = T(2),),
        particle_parameters = (w = rand(T, 1, 4), k = [1, 2, 3, 4]),
        species = specieslist, speciesindex = [1, 2, 2, 1])
    refuses = r"^ArgumentError: the group \"/p\" holds objects of a ParticleList; h5save replaces them only with overwrite = true"
    mktempdir() do dir
        f = joinpath(dir, "pparams.h5")
        h5open(f, "w") do file
            ParticleMethods.h5save(file, plh)
            @test read(file["particle_parameters/w"]) == plh.w
            @test read(file["particle_parameters/k"]) == plh.k
        end
        loaded = ParticleList(f)
        @test loaded == plh
        @test eltype(loaded) === T
        @test eltype(loaded.w) === T
        @test size(loaded.w) == (1, 4)
        @test eltype(loaded.k) == Int
        @test size(loaded.k) == (4,)
        @test GeometricBase.h5load(ParticleList, f) == plh

        # an array that is not an `Array`, a range or a strided view, is written by its values
        M = T[1 2 3 4; 5 6 7 8]
        plv = ParticleList(rand(T, 2, 4); variables = vars,
            particle_parameters = (
                w = view(M, 1:1, :), r = 1:4, f = [true, false, true, true]))
        h5open(f, "r+") do file
            ParticleMethods.h5save(file, plv; path = "/v")
        end
        loadedv = ParticleList(f, "/v")
        @test loadedv == plv
        @test loadedv.w == T[1 2 3 4]
        @test loadedv.f isa Vector{Bool}

        # so is a list-wide parameter
        plw = ParticleList(rand(T, 2, 4); variables = vars,
            parameters = (s = view(M, 1, :), t = transpose(M), r = 2:5,
                b = BitVector([true, false])))
        h5open(f, "r+") do file
            ParticleMethods.h5save(file, plw; path = "/w")
        end
        loadedw = ParticleList(f, "/w")
        @test loadedw == plw
        @test loadedw.s isa Vector{T} && loadedw.s == T[1, 2, 3, 4]
        @test loadedw.t isa Matrix{T} && loadedw.t == permutedims(M)
        @test loadedw.r == 2:5
        @test loadedw.b isa Vector{Bool} && loadedw.b == [true, false]

        # the group of the per-particle parameters alone holds a list
        h5open(f, "r+") do file
            ParticleMethods.h5save(file, plh; path = "/p")
            for name in ("particles", "variables", "parameters", "species")
                delete_object(file["p"], name)
            end
            @test_throws refuses ParticleMethods.h5save(file, plh; path = "/p")
            @test keys(file["p"]) == ["particle_parameters"]
            # overwrite = true replaces it, with the new per-particle parameters
            pln2 = ParticleList(rand(T, 2, 4); variables = vars,
                particle_parameters = (u = T[4 3 2 1],))
            ParticleMethods.h5save(file, pln2; path = "/p", overwrite = true)
            @test ParticleList(file, "/p") == pln2
            @test keys(file["p/particle_parameters"]) == ["u"]
        end

        # a parameter whose element type has no HDF5 datatype throws before anything is
        # written, so the list saved before stays whole, also with overwrite = true. The test
        # reads the function and the arguments of the MethodError, because its message spells
        # the type argument `::Type{Any}` or `::Core.TypeEgal{Any}`, by Julia version
        nodatatype(f) =
            try
                f()
                false
            catch e
                e isa MethodError && e.f === HDF5.hdf5_type_id &&
                    e.args === (Any, Val(false))
            end
        for kw in ((particle_parameters = (u = Any[1, 2, 3, 4],),), (parameters = (u = Any[1],),))
            plx = ParticleList(rand(T, 2, 4); variables = vars, kw...)
            h5open(f, "r+") do file
                before = ParticleList(file, "/p")
                @test nodatatype(() -> ParticleMethods.h5save(
                    file, plx; path = "/p", overwrite = true))
                @test ParticleList(file, "/p") == before
                @test nodatatype(() -> ParticleMethods.h5save(file, plx; path = "/x"))
                @test !haskey(file, "x")
            end
        end

        # an element type that HDF5 stores as a compound type throws before anything is written,
        # so the list saved before stays whole
        for (kind, x) in (
            ("per-particle parameter", [1 // 2, 3 // 4, 5 // 6, 7 // 8]),
            ("per-particle parameter", [(1, 2), (3, 4), (5, 6), (7, 8)]),
            ("per-particle parameter", [(a = 1.0,), (a = 2.0,), (a = 3.0,), (a = 4.0,)]),
            ("per-particle parameter", [1 // 2 + 1 // 3 * im, 1, 2, 3]),
            ("parameter", [1 // 2]), ("parameter", 1 // 2), ("parameter", (1, 2)),
            ("parameter", (a = 1.0, b = 2)))
            kw = kind == "parameter" ? (parameters = (u = x,),) :
                 (particle_parameters = (u = x,),)
            plx = ParticleList(rand(T, 2, 4); variables = vars, kw...)
            ET = x isa AbstractArray ? eltype(x) : typeof(x)
            compound = Regex("^ArgumentError: h5save cannot write the $kind u of element " *
                             "type \\Q$ET\\E, which HDF5 stores as a compound type")
            h5open(f, "r+") do file
                before = ParticleList(file, "/p")
                @test_throws compound ParticleMethods.h5save(
                    file, plx; path = "/p", overwrite = true)
                @test ParticleList(file, "/p") == before
                @test_throws compound ParticleMethods.h5save(file, plx; path = "/x")
                @test !haskey(file, "x")
            end
        end

        # a list whose element type has no HDF5 datatype throws before anything is written, so
        # the list saved before stays whole
        pla = ParticleList(Matrix{Any}(undef, 2, 0); variables = vars,
            species = Species{Any}[], speciesindex = Int[])
        h5open(f, "r+") do file
            before = ParticleList(file, "/p")
            @test nodatatype(() -> ParticleMethods.h5save(
                file, pla; path = "/p", overwrite = true))
            @test ParticleList(file, "/p") == before
            @test nodatatype(() -> ParticleMethods.h5save(file, pla; path = "/a"))
            @test !haskey(file, "a")
        end

        # a list whose element type HDF5 stores as a compound type throws before anything is
        # written, so the list saved before stays whole
        plr = ParticleList(
            Rational{Int}[1 // 2 1 // 3; 1 // 4 1 // 5]; variables = (x = 1, v = 2))
        compound_list = Regex("^ArgumentError: h5save cannot write a ParticleList of element " *
                              "type \\Q$(eltype(plr))\\E, which HDF5 stores as a compound type")
        h5open(f, "r+") do file
            before = ParticleList(file, "/p")
            @test_throws compound_list ParticleMethods.h5save(
                file, plr; path = "/p", overwrite = true)
            @test ParticleList(file, "/p") == before
            @test_throws compound_list ParticleMethods.h5save(file, plr; path = "/r")
            @test !haskey(file, "r")
        end

        # a complex element type is written and reads back as itself
        plc = ParticleList(
            rand(T, 2, 4); variables = vars, parameters = (c = Complex{T}(1, 2),),
            particle_parameters = (
                z = Complex{T}[1, 2im, 3, 4im], y = Complex{Bool}[1, im, 0, 1]))
        h5open(f, "r+") do file
            ParticleMethods.h5save(file, plc; path = "/c")
        end
        loadedc = ParticleList(f, "/c")
        @test loadedc == plc
        @test loadedc.c isa Complex{T}
        @test eltype(loadedc.z) === Complex{T}
        @test eltype(loadedc.y) === Complex{Bool}

        # a name that HDF5 reads as a path, not as one link, throws before anything is written
        badname(s) = Regex("^ArgumentError: h5save cannot write the name \"\\Q$s\\E\" as one HDF5 link")
        for s in ("/outside", "a/b", ".", "")
            n = Symbol(s)
            for plx in (ParticleList(rand(T, 2, 4); variables = (; n => 1, :v => 2)),
                ParticleList(rand(T, 2, 4); variables = vars, parameters = (; n => T(1))),
                ParticleList(rand(T, 2, 4); variables = vars,
                particle_parameters = (; n => rand(T, 4))))
                h5open(f, "r+") do file
                    @test_throws badname(s) ParticleMethods.h5save(file, plx; path = "/y")
                    @test !haskey(file, "y")
                    @test !haskey(file, "outside")
                end
            end
        end
    end
end
