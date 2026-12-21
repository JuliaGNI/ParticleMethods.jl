using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow"] : ARGS

if "core" in GROUPS
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
    @safetestset "Particles" include("particle.jl")
    @safetestset "Species" include("species.jl")
    @safetestset "Particle Lists" include("particle_list.jl")
    @safetestset "Particle Trajectories" include("particle_trajectory.jl")
    @safetestset "Defects" include("integration/defects.jl")
end
