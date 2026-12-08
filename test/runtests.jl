using FoodWebs
using Test
using Aqua
using ExplicitImports: test_explicit_imports

@testset "FoodWebs.jl" begin
    @testset "Aqua" begin
        Aqua.test_all(FoodWebs)
    end
    @testset "ExplicitImports" begin
        test_explicit_imports(FoodWebs)
    end
    include("topology.jl")
    include("utils.jl")
    include("randcmat.jl")
    include("stability.jl")
    include("elliptic_law.jl")
    include("layout.jl")
    include("data.jl")
    include("biomass.jl")
    include("feasible.jl")
    include("feasible_sampling.jl")
    include("dynamics.jl")
    include("type2.jl")
    include("responses.jl")
    include("loops.jl")
    include("energetics.jl")
    include("flow_networks.jl")
    include("properties.jl")
    include("motifs.jl")
    include("compartments.jl")
    include("blocks.jl")
    include("foraging.jl")
    include("aggregation.jl")
end
