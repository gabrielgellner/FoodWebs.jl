module FoodWebs

using Distributions: Beta, Distribution, Uniform, logpdf, sample
using Graphs: DiGraph, Graph, add_edge!, gdistances, has_path, is_connected, strongly_connected_components,
    vertices, weakly_connected_components
using LinearAlgebra: Diagonal, Hermitian, I, LinearAlgebra, diag, diagind, diagm, eigmax, eigvals, opnorm
using Random: AbstractRNG, Random
using SpecialFunctions: gamma
using Statistics: cov, mean, quantile, std
using PrecompileTools: PrecompileTools
using TOML: TOML

include("topology.jl")
export PredationMatrix
export food_chain_network
export may_network
export cascade_network, generalized_cascade_network
export generalized_niche_network, minimum_potential_niche_network, nested_hierarchy_network,
    niche_network
export probabilistic_niche_network, probabilistic_niche_probabilities

include("randcmat.jl")
export expected_community_matrix, random_predprey

include("stability.jl")
export numerical_abscissa, spectral_abscissa
export λ_stability, ν_stability

include("loops.jl")
export feeding_loops, heaviest_loop, loop_mask, loop_membership, loopplot, loopplot!, min_self_regulation

include("dynamics.jl")
export amplification_envelope, lotka_volterra, lotka_volterra_dynamics, lotka_volterra_problem, max_amplification, pulse_response, return_time

include("utils.jl")
export connectance, trophic_incoherence, trophic_levels
export basal_species, disconnected_from_basal, top_species
export orient_two_way_links, remove_cannibalism

include("properties.jl")
export cannibals, intermediate_species, omnivores, species_in_loops
export generality, vulnerability, mean_max_similarity, trophic_similarity
export characteristic_path_length, structural_properties

include("feasible.jl")
export FeasibleCommunities, CommunityPrior, community_matrix, coordinates, diagnose, dimension,
    fluxes, growth_rates, halfspaces, interaction_matrix, isbounded, logdensity, per_capita_halfspaces,
    structurally_singular
export ExponentialTilt, draw_growth_rates, feasible_growth_rates, mean_coordinates, sample_communities

include("type2.jl")
export TypeIIModel, handling_fractions, type2_dynamics, type2_model, type2_problem
include("responses.jl")
export ResponseModel, elasticities, response_dynamics, response_model, response_problem, response_rhs!, scale_attack

include("motifs.jl")
export motif_census, motif_ids, motif_name, motif_roles, motif_zscores, rewire_links

include("modularity.jl")
export pair_weights, web_modularity
include("partition_search.jl")
export compartments, modularity_zscore, shuffle_weights
include("species_roles.jl")
export compartment_homogeneity, species_roles
include("energy_channels.jl")
export energy_channels, source_reliance
include("block_models.jl")
export block_model, fit_block_model, fit_group_model, group_model

include("blocks.jl")
export block_random_matrix, block_spectrum, block_structure, blockplot, blockplot!, modular_connectances,
    modular_random_matrix

include("data.jl")
export FoodWeb, foodweb, foodweb_ids, read_foodweb
public foodweb_cache

include("aggregation.jl")
export lump_species, trophic_species

include("foraging.jl")
export PowerHandling, RatioHandling, diet_breadth_network, fit_diet_breadth

include("biomass.jl")
export biomass, biomass_ratios, is_inverted_pyramid, is_pyramid, pyramid_slope, steady_state_biomass
export mass_abundance_links, mass_abundance_slope, mass_level_slope, mass_ratios, massplot, massplot!

include("energetics.jl")
export assimilation_efficiencies, fluxes_from_metabolism

include("flow_networks.jl")
export FlowNetwork, ascendency, average_path_length, finn_cycling_index, mixed_trophic_impact, omnivory_index,
    throughflow, total_system_throughflow, total_system_throughput
export energy_budget, normalize_diagonal

include("layout.jl")
export foodwebplot, foodwebplot!, trophic_layout
public edge_crossings

include("elliptic_law.jl")
export eigenplot, eigenplot!, elliptic_law
export offdiag_pairs, offdiag_pairs_nz, shuffle_pairs
public EllipticLaw

include("extension_hints.jl")
include("precompile.jl")

end
