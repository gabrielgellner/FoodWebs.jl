using FoodWebs
using Test
using Aqua
using ExplicitImports: test_explicit_imports

@testset "FoodWebs.jl" begin
    @testset "Aqua" begin
        Aqua.test_all(FoodWebs)
    end
    @testset "ExplicitImports" begin
        # error hints for the extension functions have no public API
        test_explicit_imports(
            FoodWebs; all_qualified_accesses_are_public = (; ignore = (:Experimental, :register_error_hint))
        )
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
    include("modularity.jl")
    include("partition_search.jl")
    include("species_roles.jl")
    include("energy_channels.jl")
    include("block_models.jl")
    include("blocks.jl")
    include("foraging.jl")
    include("aggregation.jl")
end
