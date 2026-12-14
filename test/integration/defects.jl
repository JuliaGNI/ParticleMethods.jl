using HDF5
using ParticleMethods
using Random
using Test

Random.seed!(1234)

# eachparticle is exported and iterates over the particles
@testset "eachparticle is defined" begin
    pa = rand(6, 4)
    pl = ParticleList(pa; variables = (x = 1:3, v = 4:6))
    @test collect(eachparticle(pl)) == [pl[i] for i in 1:4]
end

# hasproperty(::ParticleList, s) must test ParticleList's own fields,
# not Particle's, once VT and PT are exhausted
@testset "hasproperty tests ParticleList, not Particle" begin
    pa = rand(6, 4)
    pl = ParticleList(pa; variables = (x = 1:3, v = 4:6))
    @test hasproperty(pl, :list)
    @test hasproperty(pl, :indices)
    @test !hasproperty(pl, :state)
end

# Particle(DT, len) must infer its return type: the length is a runtime value
@testset "Particle(DT, len) is inferred" begin
    p = @inferred Particle(Float64, 7)
    @test p.state == zeros(7)
end

# iterate on an empty list must terminate instead of indexing pl[1]
@testset "iterate on an empty ParticleList terminates" begin
    pa = zeros(6, 0)
    pl = ParticleList(pa; variables = (x = 1:3, v = 4:6))
    @test iterate(pl) === nothing
end

# collect must yield the particles; eltype stays the numeric element type
@testset "collect over a ParticleList yields its particles" begin
    pa = rand(6, 4)
    pl = ParticleList(pa; variables = (x = 1:3, v = 4:6))
    @test collect(pl) == [pl[i] for i in 1:4]
    @test eltype(pl) == Float64
end

# HDF5 round-trip must preserve a scalar variable index, not widen it
# to a 1-element range
@testset "HDF5 round-trip preserves a scalar variable index" begin
    pa = rand(7, 5)
    vars = (x = 1:3, v = 4:6, w = 7)
    pl = ParticleList(pa; variables = vars)

    mktempdir() do dir
        h5file = joinpath(dir, "roundtrip.h5")
        h5open(h5file, "w") do file
            ParticleMethods.h5save(file, pl)
        end
        plh5 = ParticleList(h5file)

        @test typeof(plh5.indices.w) == typeof(pl.indices.w)
        @test plh5.w == pl.w
    end
end

# the per-particle variable views of a scalar index are 0-dimensional views,
# the same as the particle's own view of that variable
@testset "scalar variable views match the particle views" begin
    pa = rand(7, 5)
    pl = ParticleList(pa; variables = (x = 1:3, v = 4:6, w = 7))
    @test all(pl.variables.w[i] == pl[i].w for i in axes(pa, 2))
    @test all(pl.variables.x[i] == pl[i].x for i in axes(pa, 2))
end

# pl[i] = p copies the state of p into column i; the particle of the list stays a view of it
@testset "assigning a particle writes into the list" begin
    vars = (x = 1:3, v = 4:6)
    pl = ParticleList(zeros(6, 3); variables = vars)
    other = ParticleList(ones(6, 3); variables = vars)

    pl[1] = other[1]
    @test pl.list[:, 1] == ones(6)
    @test parent(pl[1].state) === pl.list
    other.list[1, 1] = 42
    @test pl.list[1, 1] == 1

    pl[2] = Particle(collect(1.0:6.0); variables = vars)
    @test pl.list[:, 2] == 1:6
    @test pl.x[:, 2] == 1:3

    # a source that overlaps the column without being it: a row of the same list
    sq = ParticleList(reshape(collect(1.0:9.0), 3, 3); variables = (x = 1:3,))
    sq[3] = Particle(view(sq.list, 1, :); variables = (x = 1:3,))
    @test sq.list[:, 3] == [1, 4, 7]
    # a state of another length throws, also one of length one, which a broadcast would repeat
    msg = r"^DimensionMismatch: a particle with \d+ components cannot be assigned to a list"
    @test_throws msg sq[1] = Particle(zeros(2))
    @test_throws msg sq[1] = Particle([7.0])
    @test sq.list[:, 1] == 1:3

    # the particle must have the layout of the list: the same variables at the same indices
    msg = r"^ArgumentError: the layout of the particle, with the variables"
    swapped = ParticleList(rand(6, 3); variables = (v = 1:3, x = 4:6))
    @test_throws msg pl[3] = swapped[1]
    @test_throws msg pl[3] = Particle(rand(6); variables = (q = 1:6,))
    @test_throws msg pl[3] = Particle(rand(6); variables = (x = 1:3,))
    @test_throws msg pl[3] = Particle(rand(6))
    @test pl.list[:, 3] == zeros(6)
    # the order of the names and the form of an index do not change the layout
    pl[3] = Particle(collect(1.0:6.0); variables = (v = [4, 5, 6], x = 1:3))
    @test pl.list[:, 3] == 1:6

    # a view of a range by a range is a range, not a view; the layout of a particle on a range
    # state is checked by value
    for state in (1:6, 2:2:12, StepRangeLen(0.5, 0.25, 6))
        for vars in ((x = 1:3, v = 4:6), (v = 4:6, x = [1, 2, 3]))
            pl[3] = Particle(state; variables = vars)
            @test pl.list[:, 3] == state
        end
        @test_throws msg pl[3] = Particle(reverse(state); variables = (v = 1:3, x = 4:6))
        @test_throws msg pl[3] = Particle(state; variables = (v = 1:3, x = 4:6))
        @test pl.list[:, 3] == state
    end
end

# beside matrices, the stacking constructor takes a vector as the column of a single particle
@testset "the stacking constructor mixes vectors and matrices" begin
    pl = ParticleList(ones(2, 1), 2ones(2, 1), [3.0])
    @test pl.list == reshape([1, 1, 2, 2, 3], 5, 1)
    @test pl.indices == (v = 3:4, w = 5:5, x = 1:2, z = 1:4)
end

# every integer type indexes a particle, and a single non-integer index is no linear index into
# the list
@testset "a single index selects a particle" begin
    pl = ParticleList(rand(6, 3); variables = (x = 1:3, v = 4:6))
    @test pl[Int32(2)] == pl[2]
    @test_throws r"^MethodError: no method matching getindex\(::(ParticleMethods\.)?ParticleList" pl[2:3]
    @test_throws r"^MethodError: no method matching setindex!\(::(ParticleMethods\.)?ParticleList" pl[2:3] = [
        1.0, 2.0]
end

# a name that repeats a field name or another name throws an ArgumentError
@testset "a repeated name throws an ArgumentError" begin
    msg = r"^ArgumentError: the names of the variables and the parameters must be distinct"
    @test_throws msg Particle(zeros(3); variables = (x = 1:3,), parameters = (x = 1,))
    @test_throws msg Particle(zeros(3); variables = (state = 1:3,))
    @test_throws msg Particle(zeros(3); parameters = (views = 1,))
    @test_throws msg ParticleList(zeros(3, 2); variables = (x = 1:3,), parameters = (x = 1,))
    @test_throws msg ParticleList(zeros(3, 2); variables = (list = 1:3,))
    @test_throws msg ParticleList(zeros(3, 2); parameters = (species = 1,))
    # `pl[i]` builds a `Particle`, so a list checks its names against those of a particle too,
    # also when it holds no particle
    @test_throws msg ParticleList(zeros(3, 2); variables = (state = 1:3,))
    @test_throws msg ParticleList(zeros(3, 0); variables = (state = 1:3,))
end

# the keyword constructors infer their return type
function _build_matrix(z)
    ParticleList(z; variables = (x = 1:3, v = 4:6), parameters = (b = 1, a = 2.0))
end
_build_zeros() = ParticleList(Float64, 4, 6; variables = (x = 1:3, v = 4:6))
_build_xvw(x, v, w) = ParticleList(x, v, w)
@testset "the constructors infer" begin
    @test @inferred(_build_matrix(rand(6, 4))) isa ParticleList{Float64}
    @test @inferred(_build_zeros()) isa ParticleList{Float64}
    @test @inferred(_build_xvw(rand(4), rand(4), rand(4))) isa ParticleList{Float64}
end

# the HDF5 round trip keeps parameters given in any order, and h5save refuses a variable index
# that it cannot write
@testset "HDF5 round trip of parameters and of variable indices" begin
    mktempdir() do dir
        h5file = joinpath(dir, "roundtrip.h5")

        pl = ParticleList(rand(6, 3); variables = (x = 1:3, v = 4:6), parameters = (
            b = 1, a = 2.0))
        @test pl.params === (a = 2.0, b = 1)
        h5open(file -> ParticleMethods.h5save(file, pl), h5file, "w")
        @test ParticleList(h5file) == pl

        # a vector of consecutive integers reads back as the unit range that it equals
        pl = ParticleList(rand(6, 3); variables = (x = [1, 2, 3], v = 4:6))
        h5open(file -> ParticleMethods.h5save(file, pl), h5file, "w")
        @test ParticleList(h5file).indices === (v = 4:6, x = 1:3)
        @test ParticleList(h5file) == pl

        # nothing is written before the check throws
        msg = r"^ArgumentError: h5save writes a variable index as an integer or a unit range"
        for vars in ((x = 1:2:5, v = 2:2:6), (x = [1, 4], v = 2:3))
            pl = ParticleList(rand(6, 3); variables = vars)
            @test_throws msg h5open(file -> ParticleMethods.h5save(file, pl), h5file, "w")
            @test isempty(h5open(keys, h5file, "r"))
        end
    end
end

# a second h5save with overwrite = true into one group replaces the list there, with other
# variables, parameters, species and size, and keeps whatever else the group holds
@testset "a second h5save with overwrite = true replaces the list" begin
    mktempdir() do dir
        h5file = joinpath(dir, "twice.h5")
        first = ParticleList(rand(6, 3); variables = (x = 1:3, v = 4:6), parameters = (a = 1,))
        second = ParticleList(
            rand(4, 5); variables = (x = 1:2, w = 4), parameters = (b = 2.0,),
            species = [Species(:e, -1, 0.5), Species(:i, 1, 4.0)],
            speciesindex = [1, 2, 2, 1, 2])
        for path in ("/", "/run")
            h5open(h5file, "w") do file
                path == "/" || create_group(file, path)
                file[path]["notes"] = [1, 2, 3]
                ParticleMethods.h5save(file, first; path = path)
                ParticleMethods.h5save(file, second; path = path, overwrite = true)
            end
            @test ParticleList(h5file, path) == second
            @test h5open(file -> read(file[path]["notes"]), h5file, "r") == [1, 2, 3]
        end
    end
end

# the property names are the variables, the parameters and the fields
@testset "propertynames lists the variables and the parameters" begin
    pl = ParticleList(rand(6, 2); variables = (x = 1:3, v = 4:6), parameters = (a = 1,))
    @test propertynames(pl) ==
          (
        :v, :x, :a, :list, :views, :params, :variables, :indices, :species, :speciesindex,
        :pparams)
    @test propertynames(pl[1]) == (:v, :x, :a, :state, :views, :params)
    @test all(s -> hasproperty(pl, s), propertynames(pl))
    @test all(s -> hasproperty(pl[1], s), propertynames(pl[1]))
end
