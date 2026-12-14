using FoodWebs
using Test
using Random: Xoshiro
using Distributions: Exponential, Uniform, pdf
using PolytopeSamplers: CRHMC, Polytope
using Statistics: mean, std, var
using LinearAlgebra: Diagonal

# A three-species chain (2 eats 1, 3 eats 2) with fixed rates, a self-regulated resource and an
# efficiency cap of 0.5. The equilibrium rows give λ₁₂ = (1 - 3σ) / 2, γ₂₁ = (λ₂₃ + 0.2) / 3 and
# γ₃₂ = 0.05, so the polytope is the set of (σ, λ₂₃) with γ₂₁ ≤ λ₁₂ / 2, γ₃₂ ≤ λ₂₃ / 2 and every
# magnitude in [0, 5]. Drawing (σ, λ₂₃) uniformly and keeping the feasible draws samples it
# exactly, as the other coordinates are linear in them.
const CHAIN_X = [3.0, 2.0, 1.0]
const CHAIN_R = [1.0, -0.2, -0.1]
chain_communities() = FeasibleCommunities(
    food_chain_network(3), CHAIN_X; rates = CHAIN_R, self_regulation = :basal, efficiency = (0.0, 0.5),
    bounds = (0.0, 5.0)
)
function chain_rejection(rng, n)
    kept = Tuple{Float64, Float64, Float64, Float64}[]
    while length(kept) < n
        σ, λ23 = rand(rng) / 3, 5 * rand(rng)
        λ12, γ21, γ32 = (1 - 3σ) / 2, (λ23 + 0.2) / 3, 0.05
        γ21 <= λ12 / 2 && γ32 <= λ23 / 2 && push!(kept, (σ, λ12, γ21, λ23))
    end
    return kept
end

@testset "polytope and emptiness" begin
    fc = chain_communities()
    P, H = Polytope(fc), halfspaces(fc)
    @test P.lower == H.lower && P.upper == H.upper && P.A == H.A && P.C == H.C && P.d == H.d
    @test !isempty(fc)
    # rates that fail a necessary condition, and a budget that cannot balance
    @test isempty(FeasibleCommunities(food_chain_network(2), ones(2); rates = [-1.0, 0.5], self_regulation = :none))
    @test isempty(FeasibleCommunities(food_chain_network(2), ones(2); rates = [0.1, -1.0], efficiency = 0.5))
end

@testset "uniform sampling" begin
    fc = chain_communities()
    res = sample_communities(Xoshiro(31), fc; target_ess = 1000)
    @test res.converged
    θ = res.points
    k(kind, i, j) = findfirst(c -> c == (kind = kind, i = i, j = j), coordinates(fc))
    σ, λ23 = θ[k(:self, 1, 1), :], θ[k(:loss, 2, 3), :]
    exact = chain_rejection(Xoshiro(32), 200_000)
    ess = res.diagnostics.min_ess
    for (sampled, reference) in ((σ, first.(exact)), (λ23, last.(exact)))
        # means within 4 Monte Carlo standard errors, and matching spread
        @test abs(mean(sampled) - mean(reference)) < 4 * std(reference) / sqrt(ess)
        @test std(sampled) ≈ std(reference) rtol = 0.1
    end
    # every sample is an equilibrium with the chain's signs
    for c in res.communities[1:50:end]
        @test c.r .+ c.A * CHAIN_X ≈ zeros(3) atol = 1.0e-7
        @test c.A[1, 2] <= 0 <= c.A[2, 1] && c.A[2, 3] <= 0 <= c.A[3, 2]
        @test c.J ≈ CHAIN_X .* c.A
    end
end

@testset "sampling without the community matrices" begin
    fc = chain_communities()
    full = sample_communities(Xoshiro(31), fc; target_ess = 200)
    lean = sample_communities(Xoshiro(31), fc; target_ess = 200, communities = false)
    @test lean.communities === nothing
    @test lean.points == full.points
    @test isequal(lean.diagnostics, full.diagnostics)
    @test (lean.converged, lean.per_capita, lean.nchains) == (full.converged, full.per_capita, full.nchains)
    # the chains' coordinates are those of the per capita polytope, in equal blocks per chain
    @test size(lean.points, 2) % lean.nchains == 0
    H = per_capita_halfspaces(fc)
    @test lean.scale == H.scale
    θ = lean.points ./ lean.scale
    @test H.C * θ ≈ repeat(H.d, 1, size(θ, 2)) atol = 1.0e-8
    @test community_matrix(fc, lean.points[:, 7]) == full.communities[7].J
end

@testset "two-species segment" begin
    # 2 eats 1, only the resource self-regulates: σ is uniform on [0, (r₁ - x₂ γ / e) / x₁]
    x, r, e = [2.0, 0.5], [3.0, -0.4], 0.25
    fc = FeasibleCommunities(Bool[0 1; 0 0], x; rates = r, self_regulation = :basal, efficiency = (0.0, e))
    top = (r[1] - x[2] * (-r[2] / x[1]) / e) / x[1]
    res = sample_communities(Xoshiro(33), fc; target_ess = 1000)
    σ = res.points[findfirst(c -> c.kind === :self, coordinates(fc)), :]
    @test minimum(σ) >= -1.0e-9 && maximum(σ) <= top + 1.0e-9
    @test abs(mean(σ) - top / 2) < 4 * top / sqrt(12 * res.diagnostics.min_ess)
    @test var(σ) ≈ top^2 / 12 rtol = 0.1
end

@testset "sampling a prior" begin
    fc = chain_communities()
    prior = CommunityPrior(; interaction = Exponential(1.0))
    exact = chain_rejection(Xoshiro(34), 200_000)
    # importance weights: the exponential density of the losses and gains that vary
    w = [pdf(Exponential(1.0), λ12) * pdf(Exponential(1.0), γ21) * pdf(Exponential(1.0), λ23) for (_, λ12, γ21, λ23) in exact]
    weighted(v) = sum(w .* v) / sum(w)
    k(kind, i, j) = findfirst(c -> c == (kind = kind, i = i, j = j), coordinates(fc))
    for sampler in (nothing, CRHMC())
        res = sample_communities(Xoshiro(35), fc, prior; target_ess = 1000, sampler)
        @test res.converged
        λ23 = res.points[k(:loss, 2, 3), :]
        reference = weighted(last.(exact))
        spread = sqrt(weighted((last.(exact) .- reference) .^ 2))
        @test abs(mean(λ23) - reference) < 4 * spread / sqrt(res.diagnostics.min_ess)
    end
    # the prior pulls the loss λ₂₃ down from its uniform mean
    @test weighted(last.(exact)) < mean(last.(exact))
end

@testset "per capita invariances" begin
    # J = diag(x) A is similar to B = A diag(x), and a coordinate at A[i, j] has the per capita
    # rate θ x[j]. Mapping each sampled point to these rates gives a point of the matching polytope
    # with the same spectrum.
    web = generalized_cascade_network(Xoshiro(37), 12, 0.15; basal_paths = true)
    x = 2.0 .^ (trophic_levels(web) .- 1)
    per_capita(fc, θ) = [c.kind === :growth ? θ[k] : θ[k] * fc.x[c.j] for (k, c) in enumerate(coordinates(fc))]
    inside(fc, θ) = isfinite(logdensity(CommunityPrior(), fc, θ; atol = 1.0e-7))

    # a pyramid is x = 1 with the per capita efficiency band [0, 0.3 x_prey / x_pred] on each link
    pyramid = FeasibleCommunities(web, x; efficiency = (0.0, 0.3), per_capita_bounds = (0.0, 5.0))
    hi = [web[i, j] && i != j ? 0.3 * x[i] / x[j] : 0.0 for i in 1:12, j in 1:12]
    flat = FeasibleCommunities(web, ones(12); efficiency = (zero(hi), hi), bounds = (0.0, 5.0))
    res = sample_communities(Xoshiro(38), pyramid; target_ess = 100)
    for θ in eachcol(res.points[:, 1:25:end])
        B = per_capita(pyramid, θ)
        @test inside(flat, B)
        J = community_matrix(pyramid, θ)
        @test community_matrix(flat, B) ≈ Diagonal(1 ./ x) * J * Diagonal(x)
    end

    # under per capita bounds, rescaling x rescales the coordinates and leaves J unchanged
    scaled = FeasibleCommunities(web, 7 .* x; efficiency = (0.0, 0.3), per_capita_bounds = (0.0, 5.0))
    for θ in eachcol(res.points[:, 1:25:end])
        θ7 = [c.kind === :growth ? θ[k] : θ[k] / 7 for (k, c) in enumerate(coordinates(pyramid))]
        @test inside(scaled, θ7)
        @test community_matrix(scaled, θ7) ≈ community_matrix(pyramid, θ)
    end
end

@testset "growth rate draws" begin
    web = cascade_network(Xoshiro(36), 20, 0.15)
    r = draw_growth_rates(Xoshiro(1), web)
    basal = basal_species(web)
    @test all(r[basal] .> 0) && all(r[setdiff(1:20, basal)] .< 0)
    @test r == draw_growth_rates(Xoshiro(1), web)
    @test all(draw_growth_rates(Xoshiro(2), web; basal = Uniform(10, 11))[basal] .>= 10)

    # redraw until feasible; per capita bounds fit the rates at any scale of x, here biomasses of
    # at most 0.001
    web = generalized_cascade_network(Xoshiro(4), 15, 0.15; basal_paths = true)
    x = steady_state_biomass(web; efficiency = 0.5) ./ 1000
    found = feasible_growth_rates(Xoshiro(3), web, x; efficiency = (0.0, 0.5), per_capita_bounds = (0.0, 5.0))
    @test !isempty(found.communities) && found.draws >= 1
    @test found.r == feasible_growth_rates(Xoshiro(3), web, x; efficiency = (0.0, 0.5), per_capita_bounds = (0.0, 5.0)).r
    # magnitude bounds (0, 5) cap every per capita rate at 0.005, far below the basal rates
    @test_throws ErrorException feasible_growth_rates(Xoshiro(3), web, x; efficiency = (0.0, 0.5), bounds = (0.0, 5.0), maxiter = 20)
    # basal species that must lose biomass can never balance
    @test_throws ErrorException feasible_growth_rates(Xoshiro(5), web, x; basal = Uniform(-2, -1), maxiter = 5)
end

@testset "exponential priors and tilts" begin
    fc = chain_communities()
    n = length(coordinates(fc))
    kinds = [c.kind for c in coordinates(fc)]
    θ = sample_communities(Xoshiro(40), fc; target_ess = 200).points[:, 1]
    # logdensity of a tilt is −Σ rate θ over the tilted coordinates, with one rate or one per coordinate
    tilt = CommunityPrior(; loss = ExponentialTilt(2.0), gain = ExponentialTilt([-1.0, 3.0]))
    gains = findall(==(:gain), kinds)
    @test logdensity(tilt, fc, θ) ≈ -2 * sum(θ[kinds .== :loss]) - (-θ[gains[1]] + 3θ[gains[2]])
    @test_throws DimensionMismatch logdensity(CommunityPrior(; loss = ExponentialTilt([1.0])), fc, θ)

    # the sampler's density in per capita coordinates is logdensity up to a constant, with one
    # distribution shared by several kinds counted once for each coordinate
    ext = Base.get_extension(FoodWebs, :FoodWebsPolytopeSamplersExt)
    allocations(f, x) = (f(x); @allocated f(x))
    w, scale, _ = ext.feasible_warmup(Xoshiro(43), fc, true)
    θ2 = sample_communities(Xoshiro(44), fc; target_ess = 200).points[:, 2]
    for prior in (
            CommunityPrior(; interaction = Exponential(1.0)),
            CommunityPrior(; loss = Exponential(2.0), gain = Uniform(0, 5), self_regulation = Exponential(1.0)),
            tilt,
        )
        ℓ = ext.prior_target(w, prior, fc, scale).logdensity.f
        @test ℓ(θ ./ scale) - ℓ(θ2 ./ scale) ≈ logdensity(prior, fc, θ) - logdensity(prior, fc, θ2)
        @test allocations(ℓ, θ ./ scale) == 0
    end

    # the uniform means, and a tilt of rate 0 gives them
    means = mean_coordinates(Xoshiro(41), fc; target_ess = 2000)
    @test length(means.coordinate) == n && length(means.loss) == count(==(:loss), kinds)
    flat = sample_communities(Xoshiro(42), fc, CommunityPrior(; loss = ExponentialTilt(0.0)); target_ess = 2000)
    @test vec(mean(flat.points; dims = 2)) ≈ means.coordinate rtol = 0.05

    # the exact path (ExponentialTarget) and the general density agree, for both signs of the tilt
    # and for exponential distributions
    for prior in (
            CommunityPrior(; loss = ExponentialTilt(2 ./ means.loss), gain = ExponentialTilt(2 ./ means.gain)),
            CommunityPrior(; loss = ExponentialTilt(-1 ./ means.loss), gain = ExponentialTilt(-1 ./ means.gain)),
            CommunityPrior(; interaction = Exponential(1.0)),
        )
        exact = sample_communities(Xoshiro(43), fc, prior; target_ess = 2000)
        general = sample_communities(Xoshiro(44), fc, prior; target_ess = 2000, exact = false)
        @test exact.converged && general.converged
        @test vec(mean(exact.points; dims = 2)) ≈ vec(mean(general.points; dims = 2)) rtol = 0.06
    end
    # a positive tilt lowers the losses, a negative one raises them
    down = sample_communities(Xoshiro(45), fc, CommunityPrior(; loss = ExponentialTilt(2 ./ means.loss)); target_ess = 1000)
    up = sample_communities(Xoshiro(46), fc, CommunityPrior(; loss = ExponentialTilt(-1 ./ means.loss)); target_ess = 1000)
    losses = kinds .== :loss
    @test all(vec(mean(down.points[losses, :]; dims = 2)) .< means.loss .< vec(mean(up.points[losses, :]; dims = 2)))

    # a tilt that does not decrease does not normalize on an unbounded polytope
    loop = FeasibleCommunities(Bool[0 1; 1 0], ones(2); self_regulation = :none)
    @test !isbounded(loop)
    @test_throws ArgumentError sample_communities(Xoshiro(47), loop, CommunityPrior(; loss = ExponentialTilt(-1.0)))
    @test_throws ArgumentError sample_communities(
        Xoshiro(47), loop, CommunityPrior(; growth = (basal = nothing, consumer = ExponentialTilt(-1.0)))
    )
end

@testset "growth priors by role" begin
    web = niche_network(Xoshiro(601), 12, 0.15; basal_paths = true)
    fc = FeasibleCommunities(web, ones(12); efficiency = (0.0, 0.5), bounds = (0.0, 5.0))
    prior = CommunityPrior(; growth = (basal = Uniform(0, 5), consumer = Uniform(-1, 0)))
    res = sample_communities(Xoshiro(48), fc, prior; target_ess = 20)
    growth = [c.kind === :growth for c in coordinates(fc)]
    basal = [c.i in basal_species(web) for c in coordinates(fc)]
    r = res.points[growth .& basal, :]
    @test !isempty(r) && all(-1.0e-9 .<= r .<= 5 + 1.0e-9)
    r = res.points[growth .& .!basal, :]
    @test !isempty(r) && all(-1 - 1.0e-9 .<= r .<= 1.0e-9)
end

@testset "sampling in per capita coordinates" begin
    # biomasses over six orders of magnitude. The equilibrium rows of halfspaces(fc) hold at the
    # points to within 1e-7 of their row lengths (sampling in the coordinates of fc left them at
    # up to 2e-8 on these webs and 5e-3 on Tuesday Lake), and every constraint in the per capita
    # coordinates to within 1e-6, as the warmup's linear programs hold to the solver's
    # feasibility tolerance
    function violations(fc, X)
        P, Q = halfspaces(fc), per_capita_halfspaces(fc)
        S = length(fc.x)
        nC = [sqrt(sum(abs2, r)) for r in eachrow(P.C[1:S, :])]
        Φ = X ./ Q.scale
        per_capita = max(
            maximum(Q.lower .- Φ), maximum(Φ .- Q.upper), maximum(abs.(Q.C * Φ .- Q.d)),
            isempty(Q.b) ? -Inf : maximum(Q.A * Φ .- Q.b)
        )
        return (; equilibrium = maximum(abs.(P.C[1:S, :] * X .- P.d[1:S]) ./ nC), per_capita)
    end
    wide_communities(seed) = FeasibleCommunities(
        niche_network(Xoshiro(seed + 500), 15, 0.15; basal_paths = true),
        exp10.(6 .* rand(Xoshiro(seed + 900), 15) .- 3); efficiency = (0.0, 0.3)
    )
    for seed in 1:4
        fc = wide_communities(seed)
        s = sample_communities(Xoshiro(seed), fc; target_ess = 200)
        @test s.converged && s.per_capita
        v = violations(fc, s.points)
        @test v.equilibrium < 1.0e-7 && v.per_capita < 1.0e-6
    end
    @test !sample_communities(Xoshiro(9), chain_communities(); target_ess = 100, per_capita = false).per_capita
    @test_throws ArgumentError sample_communities(Xoshiro(1), chain_communities(); per_capita = :yes)
    # both coordinates sample the same distributions, uniform and tilted
    fc = chain_communities()
    for prior in (nothing, CommunityPrior(; loss = ExponentialTilt(2.0), interaction = Exponential(1.0)))
        args = prior === nothing ? () : (prior,)
        a = sample_communities(Xoshiro(50), fc, args...; target_ess = 2000)
        b = sample_communities(Xoshiro(51), fc, args...; target_ess = 2000, per_capita = false)
        @test vec(mean(a.points; dims = 2)) ≈ vec(mean(b.points; dims = 2)) rtol = 0.05
    end
end

@testset "no extension hint once PolytopeSamplers is loaded" begin
    err = try
        sample_communities("not a polytope")
    catch e
        e
    end
    @test err isa MethodError && !contains(sprint(showerror, err), "package extension")
end
