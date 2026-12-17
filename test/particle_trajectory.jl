import GeometricBase
using GeometricBase: h5load, h5save, timesteps
using HDF5
using ParticleMethods
using Test

# A list of 7 rows and 4 particles, the variables `x = 1:3`, `v = 4:6` and `w = 7`,
# a parameter, a per-particle parameter and two species.
function _fixture(T, list = reshape(T.(1:28), 7, 4))
    ParticleList(list; variables = (x = 1:3, v = 4:6, w = 7), parameters = (a = 2.0,),
        particle_parameters = (q = [1.0 2.0 3.0 4.0],),
        species = [Species(:e, -1, T(0.5)), Species(:i, 2, 4)], speciesindex = [1, 2, 2, 1])
end

@testset "creation ($T)" for T in (Float32, Float64)
    pl = _fixture(T)
    mktempdir() do dir
        f = joinpath(dir, "traj.h5")
        h5open(f, "w") do file
            traj = ParticleTrajectory(file, pl, zero(T), 5; path = "/traj")
            @test traj isa ParticleTrajectory
            g = file["traj"]
            @test read_attribute(g, "nstored") === 1
            @test size(g["particles"]) == (7, 4, 5)
            @test eltype(g["particles"]) == T
            @test g["particles"][:, :, 1] == pl.list
            @test all(iszero, g["particles"][:, :, 2:5])
            @test HDF5.get_chunk(g["particles"]) == (7, 4, 1)
            @test size(g["t"]) == (5,)
            @test eltype(g["t"]) == T
            @test g["t"][1] == 0
            @test HDF5.get_chunk(g["t"]) == (5,)
            @test issubset(["variables", "parameters", "particle_parameters", "species"],
                keys(g))
            @test length(traj) == 1
            @test traj[1] == pl
            @test eltype(traj[1]) == T
        end

        # a second trajectory in the same group, a group that holds a list, a step count below
        # one, and a group that holds any one object of a trajectory or a list
        h5open(f, "r+") do file
            @test_throws r"^ArgumentError: the group \"/traj\" holds objects of a ParticleList or a ParticleTrajectory" ParticleTrajectory(
                file, pl, zero(T), 5; path = "/traj")
            traj = ParticleTrajectory(file; path = "/traj")
            @test length(traj) == 1
            @test traj[1] == pl
            @test read_attribute(file["traj"], "nstored") === 1

            h5save(file, pl; path = "/list")
            before = keys(file["list"])
            @test_throws r"^ArgumentError: the group \"/list\" holds objects" ParticleTrajectory(
                file, pl, zero(T), 5; path = "/list")
            @test keys(file["list"]) == before
            @test !haskey(attributes(file["list"]), "nstored")

            @test_throws r"^ArgumentError: a ParticleTrajectory needs nsteps ≥ 1, got 0" ParticleTrajectory(
                file, pl, zero(T), 0; path = "/zero")
            @test !haskey(file, "zero")

            for name in ("particles", "t", "variables", "parameters", "particle_parameters", "species")
                g = create_group(file, "one_$name")
                g[name] = [1.0]
                @test_throws r"^ArgumentError: the group \"/one_\w+\" holds objects" ParticleTrajectory(
                    file, pl, zero(T), 5; path = "/one_$name")
                @test keys(g) == [name]
                @test !haskey(attributes(g), "nstored")
            end

            # a group that holds only the counter of a trajectory
            g = create_group(file, "counter")
            attrs(g)["nstored"] = 7
            @test_throws r"^ArgumentError: the group \"/counter\" has an attribute nstored" ParticleTrajectory(
                file, pl, zero(T), 3; path = "/counter")
            @test isempty(keys(g))
            @test read_attribute(g, "nstored") == 7

            # a group that holds other objects takes the trajectory and keeps them
            g = create_group(file, "fields")
            g["E"] = [1.0, 2.0]
            traj = ParticleTrajectory(file, pl, zero(T), 2; path = "/fields")
            @test traj[1] == pl
            @test read(g["E"]) == [1.0, 2.0]
        end
    end
end

@testset "a time type other than the element type" begin
    pl = _fixture(Float32)
    mktempdir() do dir
        h5open(joinpath(dir, "traj.h5"), "w") do file
            traj = ParticleTrajectory(file, pl, 0.0, 2)
            @test eltype(file["t"]) == Float64
            push!(traj, pl, 1 / 3)
            @test timesteps(traj) == [0.0, 1 / 3]
            @test timesteps(traj) isa Vector{Float64}
            @test eltype(traj[2]) == Float32

            # a time that does not convert to the type of `t₀` throws before anything is written,
            # also on a trajectory that is opened again
            itraj = ParticleTrajectory(file, pl, 0, 2; path = "/int")
            @test_throws r"^InexactError: Int64\(0\.5\)$" push!(itraj, fill(9.0f0, 7, 4), 0.5)
            @test length(itraj) == 1
            @test all(iszero, file["int/particles"][:, :, 2])
            @test_throws r"^InexactError: Int64\(0\.5\)$" push!(
                ParticleTrajectory(file; path = "/int"), pl, 0.5)
            @test length(itraj) == 1
            @test all(iszero, file["int/particles"][:, :, 2])
            push!(itraj, pl, 3)
            @test timesteps(itraj) == [0, 3]
            @test timesteps(itraj) isa Vector{Int}

            # the time of step 1 is t₀
            ttraj = ParticleTrajectory(file, pl, 0.25, 2; path = "/t0")
            @test timesteps(ttraj) == [0.25]
            @test file["t0/t"][1] == 0.25

            # a complex time reads back as itself
            ctraj = ParticleTrajectory(file, pl, 0.0im, 1; path = "/complex")
            push!(ctraj, pl, 1 + 2im)
            @test timesteps(ParticleTrajectory(file; path = "/complex")) == [0, 1 + 2im]
            @test timesteps(ctraj) isa Vector{ComplexF64}

            # a string time, which HDF5 stores as a variable-length string, takes new steps
            # after the trajectory is opened again
            straj = ParticleTrajectory(file, pl, "t0", 1; path = "/string")
            push!(straj, pl, "t1")
            reopened = ParticleTrajectory(file; path = "/string")
            @test reopened isa ParticleTrajectory{Float32, String}
            push!(reopened, pl, "t2")
            @test timesteps(reopened) == ["t0", "t1", "t2"]
            @test timesteps(reopened) isa Vector{String}
        end
    end
end

@testset "a step count larger than one chunk of t" begin
    pl = _fixture(Float64)
    mktempdir() do dir
        h5open(joinpath(dir, "traj.h5"), "w") do file
            ParticleTrajectory(file, pl, 0.0, 2000; path = "/long")
            @test HDF5.get_chunk(file["long/t"]) == (1024,)
            ParticleTrajectory(file, pl, 0.0, 1024; path = "/exact")
            @test HDF5.get_chunk(file["exact/t"]) == (1024,)
            ParticleTrajectory(file, pl, 0.0, 2; chunk = (7, 2, 1), path = "/chunk")
            @test HDF5.get_chunk(file["chunk/particles"]) == (7, 2, 1)

            # a step count of an integer type other than `Int`
            for n in (Int32(3), UInt8(3), big(3))
                traj = ParticleTrajectory(file, pl, 0.0, n; path = "/n_$(typeof(n))")
                @test size(file["n_$(typeof(n))/particles"]) == (7, 4, 3)
                @test HDF5.get_chunk(file["n_$(typeof(n))/t"]) == (3,)
                @test length(traj) == 1
            end
        end
    end
end

@testset "a type that HDF5 does not read back as itself writes nothing ($T)" for T in (
    Float32, Float64)
    pl = _fixture(T)
    mktempdir() do dir
        h5open(joinpath(dir, "traj.h5"), "w") do file
            # Bool, a time axis of two values; Complex{Bool}, which is refused for the element and
            # the time type; Float16, Int128 and Char, for which HDF5 has no datatype; BigFloat,
            # which HDF5 cannot write; Rational, which it reads back as named tuples; a
            # SubString, which it reads back as a String
            for (i, t₀) in enumerate((
                true, Complex{Bool}(false), Float16(0), ComplexF16(0),
                Int128(0), '0', big(T(0)), 0 // 1, SubString("01", 1, 1)))
                p = "/time$i"
                msg = Regex("^ArgumentError: a ParticleTrajectory cannot store the time type " *
                            "\\Q$(typeof(t₀))\\E; ")
                @test_throws msg ParticleTrajectory(file, pl, t₀, 2; path = p)
                @test !haskey(file, p)
            end

            # a list of Complex{Bool} holds no particles, because a species needs a positive mass;
            # the last three types, a union of two number types, a complex type of that union and
            # Union{}, are no single number type of HDF5, each on a list with no particles
            for (i, list) in enumerate((
                zeros(Complex{Bool}, 2, 0), fill(Float16(1), 2, 3),
                fill(Int128(1), 2, 3), big.(ones(T, 2, 3)), fill(1 // 2, 2, 3),
                Matrix{Union{Int32, Float64}}(undef, 2, 0),
                Matrix{Complex{Union{Int32, Float64}}}(undef, 2, 0),
                Matrix{Union{}}(undef, 2, 0)))
                p = "/element$i"
                q = isempty(list) ?
                    ParticleList(list; variables = (x = 1, v = 2),
                    species = Species{eltype(list)}[], speciesindex = Int[]) :
                    ParticleList(list; variables = (x = 1, v = 2))
                msg = Regex("^ArgumentError: a ParticleTrajectory cannot store the element " *
                            "type \\Q$(eltype(list))\\E; ")
                @test_throws msg ParticleTrajectory(file, q, zero(T), 2; path = p)
                @test !haskey(file, p)
            end

            # an existing group stays as it was
            g = create_group(file, "existing")
            @test_throws r"^ArgumentError: a ParticleTrajectory cannot store the element type Float16; " ParticleTrajectory(
                file, ParticleList(fill(Float16(1), 2, 3); variables = (x = 1, v = 2)), zero(T),
                2; path = "/existing")
            @test isempty(keys(g))
            @test !haskey(attributes(g), "nstored")
            @test sort(keys(file)) == ["existing"]

            # the checks of h5save run before anything is written
            g = create_group(file, "badname")
            bad = ParticleList(zeros(2, 3); variables = (x = 1:2,), parameters = (var"a/b" = 1.0,))
            @test_throws r"^ArgumentError: h5save cannot write the name \"a/b\"" ParticleTrajectory(
                file, bad, 0.0, 2; path = "/badname")
            @test isempty(keys(g))
            @test !haskey(attributes(g), "nstored")
        end
    end
end

@testset "the types that read back as themselves ($T)" for T in (Float32, Float64)
    reals = (Int8, UInt8, Int16, UInt16, Int32, UInt32, Int64, UInt64, Float32, Float64)
    pl = _fixture(T)
    mktempdir() do dir
        h5open(joinpath(dir, "traj.h5"), "w") do file
            # each real and complex time type, and String, on a list of element type T, also
            # after the trajectory is opened again
            for (S, t) in ((map(R -> (R, R.(0:2)), reals)...,
                map(R -> (Complex{R}, Complex{R}.(0:2, 1)), reals)...,
                (String, ["t0", "t1", "t2"])))
                p = "/time_$S"
                push!(ParticleTrajectory(file, pl, t[1], 1; path = p), pl, t[2])
                traj = push!(ParticleTrajectory(file; path = p), pl, t[3])
                @test timesteps(traj) == t
                @test timesteps(traj) isa Vector{S}
                @test traj[3] == pl
            end

            # each real element type, with a time of type T
            for S in reals
                q = ParticleList(S.(reshape(1:6, 2, 3)); variables = (x = 1, v = 2))
                p = "/element_$S"
                push!(ParticleTrajectory(file, q, T(0), 1; path = p), q, T(1))
                traj = push!(ParticleTrajectory(file; path = p), q, T(2))
                @test traj[3] == q
                @test traj[3].list isa Matrix{S}
                @test traj[2:3] isa Array{S, 3}
                @test timesteps(traj) == T[0, 1, 2]
                @test timesteps(traj) isa Vector{T}
            end

            # Bool, from a Matrix{Bool} and from a BitMatrix, each of which reads back as a
            # Matrix{Bool}; the step 2 is the negation, a BitMatrix
            for (i, list) in enumerate((Bool[1 0 1; 0 1 1], BitMatrix(Bool[1 0 1; 0 1 1])))
                q = ParticleList(list; variables = (x = 1, v = 2))
                p = "/element_Bool$i"
                push!(ParticleTrajectory(file, q, T(0), 1; path = p),
                    ParticleList(.!list; variables = (x = 1, v = 2)), T(1))
                traj = push!(ParticleTrajectory(file; path = p), q, T(2))
                @test traj[1].list == traj[3].list == list
                @test traj[2].list == .!list
                @test traj[3].list isa Matrix{Bool}
                @test traj[1:3] isa Array{Bool, 3}
                @test traj[3].species == q.species
                @test timesteps(traj) == T[0, 1, 2]
            end

            # each complex element type, on a list with no particles, because a species needs a
            # positive mass
            for S in map(R -> Complex{R}, reals)
                q = ParticleList(zeros(S, 2, 0); variables = (x = 1, v = 2),
                    species = Species{S}[], speciesindex = Int[])
                p = "/element_$S"
                push!(ParticleTrajectory(file, q, T(0), 1; path = p), q, T(1))
                traj = push!(ParticleTrajectory(file; path = p), q, T(2))
                @test traj[3] == q
                @test traj[3].list isa Matrix{S}
                @test traj[1:3] isa Array{S, 3}
                @test size(traj[1:3]) == (2, 0, 3)
                @test timesteps(traj) == T[0, 1, 2]
            end
        end
    end
end

@testset "an empty list and a list of one row ($T)" for T in (Float32, Float64)
    mktempdir() do dir
        h5open(joinpath(dir, "traj.h5"), "w") do file
            empty = ParticleList(zeros(T, 2, 0); variables = (x = 1, v = 2))
            traj = ParticleTrajectory(file, empty, zero(T), 1; path = "/empty")
            push!(traj, zeros(T, 2, 0), one(T))
            @test size(file["empty/particles"]) == (2, 0, 2)
            @test HDF5.get_chunk(file["empty/particles"]) == (2, 1, 1)
            @test length(traj) == 2
            @test traj[2] == empty
            @test size(traj[1:2]) == (2, 0, 2)

            row = ParticleList(reshape(T[1, 2, 3], 1, 3); variables = (x = 1,))
            traj = ParticleTrajectory(file, row, zero(T), 1; path = "/row")
            push!(traj, row, one(T))
            @test size(file["row/particles"]) == (1, 3, 2)
            @test HDF5.get_chunk(file["row/particles"]) == (1, 3, 1)
            @test traj[2] == row
            @test timesteps(traj) == T[0, 1]
        end
    end
end

@testset "push! ($T)" for T in (Float32, Float64)
    pl = _fixture(T)
    mktempdir() do dir
        f = joinpath(dir, "traj.h5")
        h5open(f, "w") do file
            traj = ParticleTrajectory(file, pl, zero(T), 3)
            @test push!(traj, _fixture(T, fill(T(2), 7, 4)), 2 / 10) === traj
            push!(traj, _fixture(T, fill(T(3), 7, 4)), 3 / 10)
            push!(traj, fill(4, 7, 4), 4 / 10)
            @test length(traj) == 4
            @test read_attribute(file["/"], "nstored") === 4
            for k in 2:4
                @test traj[k].list == fill(T(k), 7, 4)
                @test traj[k].list isa Matrix{T}
            end
            @test timesteps(traj) == T[0.0, 0.2, 0.3, 0.4]
            @test timesteps(traj) isa Vector{T}
            @test size(file["particles"]) == (7, 4, 4)
            @test size(file["t"]) == (4,)
            @test traj[1] == pl

            # a matrix of another size throws before anything is written
            for wrong in (zeros(T, 6, 4), zeros(T, 7, 5))
                @test_throws r"^DimensionMismatch: a state of size \(\d, \d\) cannot be pushed to a ParticleTrajectory of size \(7, 4\)" push!(
                    traj, wrong, 1.0)
                @test length(traj) == 4
                @test read_attribute(file["/"], "nstored") === 4
                @test size(file["particles"]) == (7, 4, 4)
            end
            @test_throws r"^DimensionMismatch: a state of size \(6, 4\) cannot be pushed" push!(
                traj, ParticleList(zeros(T, 6, 4)), 1.0)
            @test length(traj) == 4

            # a matrix without the strides of an Array, and one of another element type
            lazy = transpose(reshape(T.(1:28), 4, 7))
            push!(traj, lazy, 0.45)
            @test traj[5].list == lazy
            push!(traj, view(fill(6.0, 8, 5), 1:7, 1:4), 0.5)
            @test traj[6].list == fill(T(6), 7, 4)
            @test length(traj) == 6

            # non-finite values are stored as given
            m = fill(T(1), 7, 4)
            m[1, 1], m[2, 3], m[7, 4] = T(NaN), T(Inf), -T(Inf)
            push!(traj, m, Inf)
            @test isequal(traj[end].list, m)
            @test timesteps(traj)[end] == Inf

            # a matrix of an abstract element type is converted to the element type
            untyped = Matrix{Any}(fill(T(8), 7, 4))
            push!(traj, untyped, 0.8)
            @test traj[end].list == fill(T(8), 7, 4)
            @test length(traj) == 8

            # a matrix that does not convert throws before anything is written, also before
            # the datasets grow
            @test size(file["particles"]) == (7, 4, 8)
            @test_throws Regex("^InexactError: $T\\(1\\.0(f0)? \\+ 1\\.0(f0)?im\\)\$") push!(
                traj, fill(T(1) + im, 7, 4), 0.9)
            @test_throws Regex("^MethodError: Cannot `convert` an object of type Symbol to an " *
                               "object of type $T\\n") push!(traj, fill(:a, 7, 4), 0.9)
            @test length(traj) == 8
            @test size(file["particles"]) == (7, 4, 8)
            @test size(file["t"]) == (8,)
        end

        # an uncommitted slice is written over by the next step
        h5open(f, "r+") do file
            traj = ParticleTrajectory(file, pl, zero(T), 3; path = "/uncommitted")
            g = file["uncommitted"]
            g["particles"][:, :, 2] = fill(T(9), 7, 4)
            @test length(traj) == 1
            @test read_attribute(g, "nstored") === 1
            push!(traj, fill(T(5), 7, 4), 0.5)
            @test g["particles"][:, :, 2] == fill(T(5), 7, 4)
            @test length(traj) == 2
            @test traj[2].list == fill(T(5), 7, 4)
        end
    end
end

@testset "push! flushes the file" begin
    pl = _fixture(Float64)
    mktempdir() do dir
        f = joinpath(dir, "traj.h5")
        copied = joinpath(dir, "copy.h5")
        h5open(f, "w") do file
            traj = ParticleTrajectory(file, pl, 0.0, 3)
            @test traj.flush
            # a copy of the open file holds the trajectory once the constructor has flushed it
            created = joinpath(dir, "created.h5")
            cp(f, created)
            h5open(created, "r") do c
                @test read_attribute(c["/"], "nstored") === 1
                @test c["particles"][:, :, 1] == pl.list
            end
            push!(traj, fill(2.0, 7, 4), 0.2)
            # a copy of the open file holds the step once `push!` has flushed it
            cp(f, copied)
            h5open(copied, "r") do c
                @test read_attribute(c["/"], "nstored") === 2
                @test c["particles"][:, :, 2] == fill(2.0, 7, 4)
            end

            notraj = ParticleTrajectory(file, pl, 0.0, 3; path = "/noflush", flush = false)
            @test !notraj.flush
            push!(notraj, fill(2.0, 7, 4), 0.2)
            @test length(notraj) == 2
            @test !ParticleTrajectory(file; path = "/noflush", flush = false).flush
        end
    end
end

@testset "reads ($T)" for T in (Float32, Float64)
    pl = _fixture(T)
    mktempdir() do dir
        h5open(joinpath(dir, "traj.h5"), "w") do file
            traj = ParticleTrajectory(file, pl, zero(T), 4)
            push!(traj, fill(T(2), 7, 4), 1.0)
            push!(traj, fill(T(3), 7, 4), 2.0)
            @test size(file["particles"]) == (7, 4, 4)
            @test length(traj) == 3

            @test traj[2] ==
                  ParticleList(fill(T(2), 7, 4); variables = (x = 1:3, v = 4:6, w = 7),
                parameters = (a = 2.0,), particle_parameters = (q = [1.0 2.0 3.0 4.0],),
                species = [Species(:e, -1, T(0.5)), Species(:i, 2, 4)],
                speciesindex = [1, 2, 2, 1])
            @test traj[end] == traj[3]
            @test traj[end].list == fill(T(3), 7, 4)
            @test traj[2].x == fill(T(2), 3, 4)
            @test traj[2].q == [1.0 2.0 3.0 4.0]

            r = traj[2:3]
            @test r isa Array{T, 3}
            @test size(r) == (7, 4, 2)
            @test r[:, :, 1] == fill(T(2), 7, 4)
            @test r[:, :, 2] == fill(T(3), 7, 4)
            @test traj[1:3][:, :, 1] == pl.list
            @test size(traj[2:1]) == (7, 4, 0)
            @test traj[2:1] isa Array{T, 3}
            @test size(traj[10:9]) == (7, 4, 0)
            @test size(traj[0:-1]) == (7, 4, 0)

            # a unit range of any integer type
            for s in (Int32(2):Int32(3), UInt(2):UInt(3), UInt8(2):UInt8(3), big(2):big(3))
                @test traj[s] == r
                @test traj[s] isa Array{T, 3}
            end
            @test traj[Base.OneTo(Int32(3))] == traj[1:3]
            @test traj[UInt8(2):UInt8(2)] == traj[2:2]
            @test size(traj[Int32(2):Int32(1)]) == (7, 4, 0)

            # a unit range of floats is no index, as for an `Array`
            nomethod = r"^MethodError: no method matching getindex\(::(ParticleMethods\.)?ParticleTrajectory\{.*\}, ::UnitRange\{Float64\}\)"
            @test_throws nomethod traj[UnitRange(2.0, 3.0)]
            @test_throws nomethod traj[UnitRange(1.5, 2.5)]
            @test_throws nomethod traj[UnitRange(2.0, 1.0)]

            outside(i) = Regex("^BoundsError: attempt to access (ParticleMethods\\.)?ParticleTrajectory\\{.*\\} " *
                               "at index \\[\\Q$i\\E\\]\$")
            @test_throws outside(4) traj[4]
            @test_throws outside(0) traj[0]
            @test_throws outside(3:4) traj[3:4]
            @test_throws outside(0:2) traj[0:2]
            @test_throws outside(Int32(3):Int32(4)) traj[Int32(3):Int32(4)]
            @test_throws outside(UInt(3):UInt(4)) traj[UInt(3):UInt(4)]

            @test firstindex(traj) == 1
            @test lastindex(traj) == 3
            @test eachindex(traj) == 1:3

            # each read is a list of its own
            a, b = traj[2], traj[3]
            a.q[1] = 99.0
            a.list[1, 1] = 99
            @test b.q == [1.0 2.0 3.0 4.0]
            @test traj[2].q == [1.0 2.0 3.0 4.0]
            @test traj[2].list == fill(T(2), 7, 4)

            # a list-wide parameter that is an array is a copy of its own too
            withb = ParticleList(zeros(T, 2, 3); variables = (x = 1:2,), parameters = (b = [
                1.0, 2.0],))
            btraj = ParticleTrajectory(file, withb, zero(T), 1; path = "/b")
            c = btraj[1]
            c.b[1] = 99.0
            @test btraj[1].b == [1.0, 2.0]
        end
    end
end

@testset "restart ($T)" for T in (Float32, Float64)
    pl = _fixture(T)
    mktempdir() do dir
        f = joinpath(dir, "traj.h5")
        before = h5open(f, "w") do file
            traj = ParticleTrajectory(file, pl, zero(T), 2)
            push!(traj, fill(T(2), 7, 4), 1.0)
            ParticleTrajectory(file, pl, zero(T), 5; path = "/large")
            [traj[k] for k in eachindex(traj)]
        end

        h5open(f, "r+") do file
            @test length(ParticleTrajectory(file; path = "/large")) == 1
            traj = ParticleTrajectory(file)
            @test length(traj) == 2
            state = traj[end]
            push!(traj, state, 2.0)
            state.list .+= 1
            push!(traj, state, 3.0)
            @test length(traj) == 4
            @test [traj[k] for k in 1:2] == before
            @test traj[3].list == fill(T(2), 7, 4)
            @test traj[4].list == fill(T(3), 7, 4)
            @test traj[4] == ParticleList(fill(T(3), 7, 4); variables = pl.indices,
                parameters = pl.params, particle_parameters = pl.pparams,
                species = pl.species, speciesindex = pl.speciesindex)
        end

        h5open(f, "r") do file
            traj = h5load(ParticleTrajectory, file)
            @test traj isa ParticleTrajectory
            @test length(traj) == 4
            @test [traj[k] for k in 1:2] == before
            @test traj[4].list == fill(T(3), 7, 4)
            @test timesteps(traj) == T[0, 1, 2, 3]
            @test length(h5load(ParticleTrajectory, file; path = "/large")) == 1
            # a file opened "r" refuses the write with the error of HDF5
            @test_throws r"^HDF5\.API\.H5Error: " push!(traj, fill(T(4), 7, 4), 4.0)
            @test length(traj) == 4
        end
    end
end

@testset "list-wide parameters that are not an Array" begin
    m = [1.0 2.0 3.0; 4.0 5.0 6.0]
    pl = ParticleList([0.5 1.5 2.5; 3.5 4.5 5.5]; variables = (x = 1, v = 2),
        parameters = (s = view(m, 1, :), t = transpose(m), r = 1:3))
    mktempdir() do dir
        h5open(joinpath(dir, "traj.h5"), "w") do file
            traj = ParticleTrajectory(file, pl, 0.0, 2)
            @test traj[1] == pl
            @test traj[1].s isa Vector{Float64} && traj[1].s == [1.0, 2.0, 3.0]
            @test traj[1].t isa Matrix{Float64} && traj[1].t == permutedims(m)
            @test traj[1].r == 1:3
        end
    end
end

@testset "the wrong kind of group" begin
    pl = _fixture(Float64)
    mktempdir() do dir
        f = joinpath(dir, "traj.h5")
        h5open(f, "w") do file
            h5save(file, pl; path = "/list")
            ParticleTrajectory(file, pl, 0.0, 2; path = "/traj")

            @test_throws r"^ArgumentError: the group \"/list\" has no attribute nstored" ParticleTrajectory(
                file; path = "/list")
            @test_throws r"^ArgumentError: the group \"/list\" has no attribute nstored" h5load(
                ParticleTrajectory, file; path = "/list")

            # a counter beside a list of two dimensions is no trajectory either
            write_attribute(file["list"], "nstored", 1)
            @test_throws r"^ArgumentError: the dataset particles of the group \"/list\" has 2 dimensions, expected 3" ParticleTrajectory(
                file; path = "/list")

            @test_throws r"^ArgumentError: the group \"/traj\" holds a ParticleTrajectory" ParticleList(
                file, "/traj")
            @test_throws r"^ArgumentError: the group \"/traj\" holds a ParticleTrajectory" h5load(
                ParticleList, file; path = "/traj")

            # h5save refuses the group of a trajectory, also with overwrite = true, before it
            # writes anything, so an open trajectory keeps writing into its own datasets
            traj = ParticleTrajectory(file; path = "/traj")
            before = keys(file["traj"])
            for overwrite in (false, true)
                @test_throws r"^ArgumentError: the group \"/traj\" holds a ParticleTrajectory, which h5save does not replace" h5save(
                    file, pl; path = "/traj", overwrite = overwrite)
                @test keys(file["traj"]) == before
                @test size(file["traj/particles"]) == (7, 4, 2)
            end
            push!(traj, fill(70.0, 7, 4), 1.0)
            @test ParticleTrajectory(file; path = "/traj")[2].list == fill(70.0, 7, 4)
        end
        @test_throws r"^ArgumentError: the group \"/traj\" holds a ParticleTrajectory" ParticleList(
            f, "/traj")
        # the list beside it still loads
        @test ParticleList(f, "/list") == pl

        # the file-path form of h5load would return a trajectory of a closed file
        @test_throws r"^ArgumentError: h5load\(ParticleTrajectory, \".*\"\) would close the file before it returns" h5load(
            ParticleTrajectory, f)
        @test_throws r"^ArgumentError: h5load\(ParticleTrajectory, \".*\"\) would close the file" h5load(
            ParticleTrajectory, f; path = "/traj")
    end
end
