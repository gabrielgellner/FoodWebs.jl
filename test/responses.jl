using FoodWebs
using Test
using LinearAlgebra: Diagonal
using Random: Xoshiro
using PolytopeSamplers: PolytopeSamplers
using OrdinaryDiffEqRosenbrock: Rodas5P
using SciMLBase: SciMLBase

# the right-hand side of a response model as a function
response_rates(m, x) = response_rhs!(zeros(eltype(x), length(x)), x, m, 0.0)

# the Jacobian of the right-hand side by central differences
function jacobian_fd(m, x)
    S = length(x)
    δ = 1.0e-6 .* x
    return reduce(hcat, (response_rates(m, x .+ δ[k] .* (1:S .== k)) .- response_rates(m, x .- δ[k] .* (1:S .== k))) ./ (2δ[k]) for k in 1:S)
end

# a sampled community: a niche web of 12 species and a point of its polytope
function sampled_community(seed)
    web = niche_network(Xoshiro(seed + 600), 12, 0.15; basal_paths = true)
    x = exp10.(2 .* rand(Xoshiro(seed + 700), 12) .- 1)
    fc = FeasibleCommunities(web, x; efficiency = (0.0, 0.3))
    θ = sample_communities(Xoshiro(seed), fc; target_ess = 50).points[:, 1]
    return fc, θ
end

@testset "response models: Lotka–Volterra and type II cases" begin
    for seed in 1:3
        fc, θ = sampled_community(seed)
        x = fc.x
        # the defaults are the Lotka–Volterra model of θ
        m0 = response_model(fc, θ)
        @test maximum(abs, response_rates(m0, x)) < 1.0e-10 * maximum(abs, x)
        @test community_matrix(m0) ≈ community_matrix(fc, θ)
        el = elasticities(m0)
        for l in eachindex(el.F)
            @test el.link[el.prey[l], l] ≈ 1 && el.link[el.predator[l], l] ≈ 1
        end
        @test sum(abs, el.link) ≈ 2 * length(el.F)
        F = fluxes(fc, θ)
        @test el.F ≈ [F[el.prey[l], el.predator[l]] for l in eachindex(el.F)]
        # a handling fraction alone gives the dynamics and Jacobian of type2_model
        τ = 0.2 .+ 0.5 .* rand(Xoshiro(seed + 800), 12)
        m = response_model(fc, θ; handling_fraction = τ)
        consumers = [any(fc.eats[:, j]) for j in 1:12]
        @test handling_fractions(m)[consumers] ≈ τ[consumers]
        @test community_matrix(m) ≈ community_matrix(type2_model(fc, θ; handling_fraction = τ))
        y = x .* exp.(0.3 .* randn(Xoshiro(seed + 900), 12))
        @test response_rates(m, y) ≈ y .* FoodWebs.type2_per_capita!(zeros(12), y, type2_model(fc, θ; handling_fraction = τ), trues(12))
    end
end

@testset "response models: every family keeps the equilibrium and matches its elasticities" begin
    for seed in 1:3
        fc, θ = sampled_community(seed)
        x = fc.x
        rng = Xoshiro(seed + 1000)
        τ = 0.3 .* rand(rng, 12)
        kw = (;
            handling_fraction = τ, hill = 1 .+ rand(rng, 12), switching = rand(rng, 12),
            interference = 0.3 .* rand(rng, 12), mortality = 1.5 .+ rand(rng, 12), allee = 0.2,
        )
        m = response_model(fc, θ; kw...)
        # the equilibrium and fluxes are kept
        @test maximum(abs, response_rates(m, x)) < 1.0e-10 * maximum(abs, x)
        F = fluxes(fc, θ)
        el = elasticities(m)
        @test el.F ≈ [F[el.prey[l], el.predator[l]] for l in eachindex(el.F)]
        # the Jacobian from fluxes and elasticities, at the equilibrium and away from it
        @test community_matrix(m) ≈ jacobian_fd(m, x) rtol = 1.0e-6
        y = x .* exp.(0.2 .* randn(rng, 12))
        @test community_matrix(m, y) ≈ jacobian_fd(m, y) rtol = 1.0e-6
        # the elasticities of each link against their formulas at the equilibrium
        for l in eachindex(el.F)
            i, j = el.prey[l], el.predator[l]
            own = [q for q in eachindex(el.F) if el.predator[q] == j]
            ω(q) = el.F[q] / sum(el.F[own])
            ω̂(q) = ω(q)^(1 / (1 + kw.switching[j])) / sum(ω(p)^(1 / (1 + kw.switching[j])) for p in own)
            b, n = kw.hill[j], kw.switching[j]
            @test el.link[j, l] ≈ 1 - kw.interference[j]
            @test el.link[i, l] ≈ b * ((1 + n) * (1 - ω(l)) + (1 - τ[j]) * ω̂(l))
            for q in own
                q == l && continue
                @test el.link[el.prey[q], l] ≈ b * ((1 - τ[j]) * ω̂(q) - (1 + n) * ω(q))
            end
        end
        r = growth_rates(fc, θ)
        @test el.growth_elasticity ≈ [r[i] > 0 ? 1.2 : 1.0 for i in 1:12]
        @test el.self_elasticity == kw.mortality
    end
end

@testset "response models: scaling, number types and errors" begin
    fc, θ = sampled_community(4)
    m = response_model(fc, θ; handling_fraction = 0.3, hill = 1.5)
    @test community_matrix(scale_attack(m, 1.0)) ≈ community_matrix(m)
    m2 = scale_attack(m, 2.0)
    @test !(response_rates(m2, fc.x) ≈ response_rates(m, fc.x))
    @test eltype(scale_attack(m, big"2.0").a) == BigFloat
    # in place without allocating
    dx = zeros(12)
    response_rhs!(dx, fc.x, m, 0.0)
    @test (@allocated response_rhs!(dx, fc.x, m, 0.0)) == 0
    @test_throws ArgumentError response_model(fc, θ; handling_fraction = 0.6, interference = 0.5)
    @test_throws ArgumentError response_model(fc, θ; hill = 0)
    @test_throws ArgumentError response_model(fc, θ; switching = -1)
    @test_throws ArgumentError response_model(fc, θ; mortality = 0)
    @test_throws ArgumentError response_model(fc, θ; allee = 1.0)
    r = growth_rates(fc, θ)
    Ψ = [r[i] > 0 ? 0.0 : 0.2 for i in 1:12]
    @test_throws ArgumentError response_model(fc, θ; allee = Ψ)
    @test_throws DimensionMismatch response_model(fc, θ[1:(end - 1)])
end

@testset "response model dynamics" begin
    fc, θ = sampled_community(1)
    x = fc.x
    τ = 0.3
    m = response_model(fc, θ; handling_fraction = τ)
    # absent species take no part: the present species' rates are those with the absent ones at 0
    present = rand(Xoshiro(910), Bool, 12)
    y = x .* exp.(0.3 .* randn(Xoshiro(911), 12))
    rates = FoodWebs.response_rates!(zeros(12), y, m, present)
    @test rates ≈ present .* response_rates(m, present .* y)
    # the integration follows the type II model with the same handling fraction
    m2 = type2_model(fc, θ; handling_fraction = τ)
    x0 = x .* exp.(0.1 .* randn(Xoshiro(912), 12))
    kw = (; saveat = 0:1:20, abstol = 1.0e-10, reltol = 1.0e-8)
    s = response_dynamics(Rodas5P(), m, x0, (0.0, 20.0); kw...)
    @test s.retcode == SciMLBase.ReturnCode.Success
    @test s.x ≈ type2_dynamics(Rodas5P(), m2, x0, (0.0, 20.0); kw...).x rtol = 1.0e-5
    @test SciMLBase.solve(response_problem(m, x0, (0.0, 20.0)), Rodas5P(); kw...).u[end] ≈ s.x[:, end] rtol = 1.0e-5
    # a consumer with all its prey absent declines and goes extinct
    consumer = findfirst(j -> any(fc.eats[:, j]), 1:12)
    start = copy(x)
    start[fc.eats[:, consumer]] .= 0
    s = response_dynamics(Rodas5P(), m, start, (0.0, 1.0e4); extinction_threshold = 1.0e-6)
    @test !s.survivors[consumer] && isfinite(s.extinction_times[consumer]) && s.x[consumer, end] == 0
    # small pulses follow the linearization
    δ = 1.0e-3 .* x .* randn(Xoshiro(913), 12)
    p = pulse_response(Rodas5P(), m, δ, range(0, 5; length = 11); abstol = 1.0e-12, reltol = 1.0e-10)
    @test maximum(abs.(p.deviation .- p.linear)) < 0.05 * maximum(p.linear)
    @test_throws DimensionMismatch response_problem(m, x0[1:3], (0.0, 1.0))
    @test_throws DimensionMismatch pulse_response(Rodas5P(), m, δ[1:3], 0:1)
end
