# # Food webs with general functional responses at fixed fluxes
# A point of a `FeasibleCommunities` fixes the equilibrium biomasses x and the flux on every
# link, F_ij = λ_ij x_i x_j. Near the equilibrium a model with the same fluxes differs from the
# Lotka–Volterra one only in its elasticities, the percent change of each flow per percent change
# of a density. In relative units, J̃ = diag(x)⁻¹ J diag(x), each entry is a sum over the flows of
# species i of the flow per unit biomass times its elasticity (Gross et al. 2009), so a model is
# set near the equilibrium by its fluxes and its elasticities alone.
#
# Predator j meets prey l at the rate Z_lj = a_lj x_l^b_j, divides its feeding among its prey by
# the weights W_ij = Z_ij^(1+n_j) / Σ_l Z_lj^(1+n_j), and takes prey i at the rate
#
#   F_ij = x_j Z_j W_ij / (1 + h_j Z_j + c_j x_j),   Z_j = Σ_l Z_lj,
#
# with a Hill exponent b_j (1 for type II, 2 for type III), a switching exponent n_j (0 for fixed
# preferences), a handling time h_j and predator interference c_j (Beddington–DeAngelis). With
# τ_j and ι_j the shares of h_j Z_j and c_j x_j in the denominator at the equilibrium, ω_ij the
# share of prey i in the diet of j and I_j = Σ_l F_lj / x_j its intake, the fluxes are kept by
# Z_j = I_j / (1 - τ_j - ι_j), Z_ij = Z_j ω_ij^(1/(1+n_j)) / Σ_l ω_lj^(1/(1+n_j)),
# a_ij = Z_ij / x_i^b_j, h_j = τ_j / ((1 - τ_j - ι_j) Z_j) and c_j = ι_j / ((1 - τ_j - ι_j) x_j).
# Each species' self-regulation, -σ_i x_i per capita, becomes d_i x_i^(Θ_i - 1) with
# d_i = -σ_i x_i^(2 - Θ_i), and a species that grows (r_i > 0) can have an Allee effect: its
# growth r_i x_i becomes r_i' x_i^2 / (x_i + k_i), with r_i' = r_i (x_i + k_i) / x_i at the
# equilibrium and k_i = Ψ_i x_i / (1 - Ψ_i).
#
# Gross, T., Rudolf, L., Levin, S. A. & Dieckmann, U. Generalized models reveal stabilizing factors
# in food webs. Science 325, 747–750 (2009).

"""
    ResponseModel

A food web with general multispecies functional responses and the equilibrium and link fluxes of
a point of a [`FeasibleCommunities`](@ref), built by [`response_model`](@ref). Predator `j` takes
prey `i` at the rate

    F_ij = x_j Z_j W_ij / (1 + h_j Z_j + c_j x_j),
    Z_lj = a_lj x_l^b_j,  Z_j = Σ_l Z_lj,  W_ij = Z_ij^(1+n_j) / Σ_l Z_lj^(1+n_j),

and

    dx_i/dt = x_i (r_i x_i / (x_i + k_i) + d_i x_i^(Θ_i - 1)) + Σ_j e_ji F_ji - Σ_j F_ij.

The fields hold the equilibrium `x`, the growth rates `r`, self-regulation `d` and its exponent
`Θ`, the Allee constants `k` (0 without an Allee effect), and per link, sorted by predator, the
prey and predator, attack rates `a` and efficiencies `e`; per species, the handling times `h`,
interference `c`, Hill exponents `b` and switching exponents `n`. The number type is generic, so
[`scale_attack`](@ref) can take dual numbers.

[`response_rhs!`](@ref) is its right-hand side, [`community_matrix`](@ref
community_matrix(::ResponseModel)) its Jacobian and [`elasticities`](@ref) the elasticities of
its flows.
"""
struct ResponseModel{T <: Real}
    x::Vector{T}
    r::Vector{T}
    d::Vector{T}
    Θ::Vector{T}
    k::Vector{T}
    prey::Vector{Int}
    predator::Vector{Int}
    a::Vector{T}
    e::Vector{T}
    h::Vector{T}
    c::Vector{T}
    b::Vector{T}
    n::Vector{T}
    # the links of the q-th predator are starts[q]:starts[q+1]-1
    starts::Vector{Int}
end

Base.show(io::IO, m::ResponseModel) = print(io, "ResponseModel with ", length(m.x), " species and ", length(m.a), " links")

"""
    response_model(fc::FeasibleCommunities, θ; handling_fraction = 0, hill = 1, switching = 0,
                   interference = 0, mortality = 2, allee = 0)

The [`ResponseModel`](@ref) with the equilibrium biomasses of `fc` and the link fluxes,
efficiencies, growth rates and self-regulation of its point `θ`, and responses of the given shapes
at the equilibrium. Each keyword is a number for every species or one value per species:

- `handling_fraction`, `τ_j`: the fraction of its maximum rate at which predator `j` feeds, as in
  [`type2_model`](@ref);
- `hill`, `b_j`: the Hill exponent, 1 for type II and 2 for type III;
- `switching`, `n_j`: how far a predator's diet follows the relative density of its prey; the
  elasticity of the ratio of two of its fluxes to the ratio of their prey is `b_j (1 + n_j)`;
- `interference`, `ι_j`: the share of predator interference in the denominator (Beddington–
  DeAngelis), so that each flux has elasticity `1 - ι_j` to its predator; `τ_j + ι_j < 1`;
- `mortality`, `Θ_i`: the exponent of self-regulation in density, 2 in the Lotka–Volterra form;
- `allee`, `Ψ_i`: an Allee effect on growth for species with `r_i > 0` (a number applies to every
  such species), with elasticity `1 + Ψ_i` of growth to the species' density.

The defaults give the Lotka–Volterra model of `θ`, and `handling_fraction` alone gives the
dynamics of `type2_model(fc, θ; handling_fraction)`. Every choice keeps the equilibrium and the
fluxes. Throws an `ArgumentError` when a link has a gain and no loss, or a shape is out of range
(`0 ≤ τ`, `0 ≤ ι`, `τ + ι < 1`, `b > 0`, `n > -1`, `Θ > 0`, `0 ≤ Ψ < 1`, and `Ψ = 0` where
`r ≤ 0`).
"""
function response_model(
        fc::FeasibleCommunities, θ::AbstractVector{<:Real}; handling_fraction = 0, hill = 1, switching = 0,
        interference = 0, mortality = 2, allee = 0
    )
    S = length(fc.x)
    x = Vector{Float64}(fc.x)
    λ, γ, σ = link_rates(fc, θ; carried = true)
    r = growth_rates(fc, θ)
    τ = per_species(handling_fraction, S, "handling_fraction")
    b = per_species(hill, S, "hill")
    n = per_species(switching, S, "switching")
    ι = per_species(interference, S, "interference")
    Θ = per_species(mortality, S, "mortality")
    Ψ = allee isa Real ? [r[i] > 0 ? float(allee) : 0.0 for i in 1:S] : per_species(allee, S, "allee")
    links = [(i, j) for j in 1:S for i in 1:S if λ[i, j] > 0]
    predators = unique(last.(links))
    for j in predators
        0 <= τ[j] && 0 <= ι[j] && τ[j] + ι[j] < 1 ||
            throw(ArgumentError("predator $j needs 0 ≤ τ, 0 ≤ ι and τ + ι < 1, got τ = $(τ[j]), ι = $(ι[j])"))
        b[j] > 0 || throw(ArgumentError("predator $j needs a Hill exponent above 0, got $(b[j])"))
        n[j] > -1 || throw(ArgumentError("predator $j needs a switching exponent above -1, got $(n[j])"))
    end
    all(>(0), Θ) || throw(ArgumentError("the mortality exponents must be above 0"))
    for i in 1:S
        0 <= Ψ[i] < 1 || throw(ArgumentError("species $i needs 0 ≤ Ψ < 1, got $(Ψ[i])"))
        Ψ[i] == 0 || r[i] > 0 || throw(ArgumentError("species $i does not grow (r ≤ 0) and cannot have an Allee effect"))
    end
    F = [λ[i, j] * x[i] * x[j] for (i, j) in links]
    a = zeros(length(links))
    h, c = zeros(S), zeros(S)
    for j in predators
        ls = [l for l in eachindex(links) if links[l][2] == j]
        total = sum(F[ls])
        free = 1 - τ[j] - ι[j]
        Z = total / x[j] / free
        weight = [(F[l] / total)^(1 / (1 + n[j])) for l in ls]
        for (q, l) in enumerate(ls)
            a[l] = Z * weight[q] / sum(weight) / x[links[l][1]]^b[j]
        end
        h[j] = τ[j] / (free * Z)
        c[j] = ι[j] / (free * x[j])
    end
    k = [Ψ[i] * x[i] / (1 - Ψ[i]) for i in 1:S]
    r′ = [r[i] * (x[i] + k[i]) / x[i] for i in 1:S]
    d = [-σ[i] * x[i]^(2 - Θ[i]) for i in 1:S]
    e = [γ[i, j] / λ[i, j] for (i, j) in links]
    starts = [findfirst(l -> l[2] == j, links) for j in predators]
    push!(starts, length(links) + 1)
    # predators that eat nothing keep b = 1 and n = 0
    b′ = [j in predators ? b[j] : 1.0 for j in 1:S]
    n′ = [j in predators ? n[j] : 0.0 for j in 1:S]
    return ResponseModel{Float64}(x, r′, d, Θ, k, first.(links), last.(links), a, e, h, c, b′, n′, starts)
end

"""
    scale_attack(m::ResponseModel, g)

The model `m` with every attack rate multiplied by `g` and the other parameters fixed, for sweeps
of interaction strength. `g` may be a dual number. The equilibrium moves with `g`; `m.x` stays
that of `m`.
"""
function scale_attack(m::ResponseModel, g::Real)
    T = promote_type(eltype(m.a), typeof(g))
    return ResponseModel{T}(
        T.(m.x), T.(m.r), T.(m.d), T.(m.Θ), T.(m.k), m.prey, m.predator, T.(m.a) .* g, T.(m.e), T.(m.h), T.(m.c),
        T.(m.b), T.(m.n), m.starts,
    )
end

# a density raised to a power, zero at and below zero densities
_power(x, y) = x > 0 ? x^y : zero(x)

"""
    response_rhs!(dx, x, m::ResponseModel, t)

The right-hand side of the model `m` at the densities `x`, in place and without allocating, for
ODE solvers (`ODEProblem(response_rhs!, x0, tspan, m)`).
"""
response_rhs!(dx, x, m::ResponseModel, t) = response_rates!(dx, x, m, nothing)

# whether species i takes part, with `present === nothing` for every species
takes_part(present, i) = present === nothing || present[i]

# The rates of change at x with only the `present` species taking part: an absent species
# neither grows nor feeds nor is eaten, whatever its abundance, which implicit solvers can leave
# at rounding errors instead of 0
function response_rates!(dx, x, m::ResponseModel, present)
    for i in eachindex(x)
        if !takes_part(present, i)
            dx[i] = zero(eltype(dx))
            continue
        end
        growth = m.k[i] == 0 ? m.r[i] : m.r[i] * x[i] / (x[i] + m.k[i])
        self = m.Θ[i] == 2 ? m.d[i] * x[i] : m.d[i] * _power(x[i], m.Θ[i] - 1)
        dx[i] = x[i] * (growth + self)
    end
    for q in 1:(length(m.starts) - 1)
        lo, hi = m.starts[q], m.starts[q + 1] - 1
        j = m.predator[lo]
        takes_part(present, j) || continue
        b, n = m.b[j], m.n[j]
        Z = zero(eltype(dx))
        W = zero(eltype(dx))
        for l in lo:hi
            takes_part(present, m.prey[l]) || continue
            z = b == 1 ? m.a[l] * x[m.prey[l]] : m.a[l] * _power(x[m.prey[l]], b)
            Z += z
            n == 0 || (W += _power(z, 1 + n))
        end
        scale = x[j] / (1 + m.h[j] * Z + m.c[j] * x[j])
        for l in lo:hi
            i = m.prey[l]
            takes_part(present, i) || continue
            z = b == 1 ? m.a[l] * x[i] : m.a[l] * _power(x[i], b)
            f = n == 0 ? z * scale : _power(z, 1 + n) / W * Z * scale
            dx[i] -= f
            dx[j] += m.e[l] * f
        end
    end
    return dx
end

"""
    elasticities(m::ResponseModel, x = m.x)

The flows of `m` at the densities `x` and their elasticities, `∂ log flow / ∂ log x_k`: a named
tuple with the links (`prey`, `predator`), each link's flux `F` and its elasticities `link` (a
matrix over species and links, `link[k, l]` that of link `l` to species `k`), and per species the
signed growth flow `growth` and its elasticity `growth_elasticity`, and the signed self-regulation
flow `self` and its elasticity `self_elasticity`. For a link of predator `j` from prey `i`, with
`τ_j` and `ι_j` the shares of handling and interference in its denominator, `ω_ij` the share of `i`
in its diet and `ω̂_ij = Z_ij / Z_j` its share of its encounters:

- to its prey `i`: `b_j ((1 + n_j)(1 - ω_ij) + (1 - τ_j) ω̂_ij)`;
- to another prey `l` of `j`: `b_j ((1 - τ_j) ω̂_lj - (1 + n_j) ω_lj)`;
- to the predator: `1 - ι_j`.

Growth has elasticity `1 + k_i / (x_i + k_i)` (1 without an Allee effect) and self-regulation
`Θ_i`. These are the exponents of generalized models (Gross et al. 2009); at a Lotka–Volterra
point every link elasticity to its prey and predator is 1.
"""
function elasticities(m::ResponseModel, x::AbstractVector = m.x)
    S, L = length(m.x), length(m.a)
    T = promote_type(eltype(x), eltype(m.a))
    F = zeros(T, L)
    E = zeros(T, S, L)
    for q in 1:(length(m.starts) - 1)
        lo, hi = m.starts[q], m.starts[q + 1] - 1
        j = m.predator[lo]
        b, n = m.b[j], m.n[j]
        z = [m.a[l] * _power(x[m.prey[l]], b) for l in lo:hi]
        Z = sum(z)
        w = _power.(z, 1 + n)
        ω = w ./ sum(w)
        ω̂ = z ./ Z
        D = 1 + m.h[j] * Z + m.c[j] * x[j]
        τ, ι = m.h[j] * Z / D, m.c[j] * x[j] / D
        for (p, l) in enumerate(lo:hi)
            F[l] = x[j] * Z * ω[p] / D
            E[j, l] = 1 - ι
            for (s, l2) in enumerate(lo:hi)
                k = m.prey[l2]
                E[k, l] = s == p ? b * ((1 + n) * (1 - ω[p]) + (1 - τ) * ω̂[p]) : b * ((1 - τ) * ω̂[s] - (1 + n) * ω[s])
            end
        end
    end
    growth = [m.k[i] == 0 ? m.r[i] * x[i] : m.r[i] * x[i]^2 / (x[i] + m.k[i]) for i in 1:S]
    growth_elasticity = [1 + m.k[i] / (x[i] + m.k[i]) for i in 1:S]
    self = [m.d[i] * _power(x[i], m.Θ[i]) for i in 1:S]
    return (; m.prey, m.predator, F, link = E, growth, growth_elasticity, self, self_elasticity = copy(m.Θ))
end

"""
    community_matrix(m::ResponseModel, x = m.x)

The Jacobian of `m` at the densities `x`, by default its equilibrium, from its flows and their
[`elasticities`](@ref): in relative units each entry is
`J̃_ik = δ_ik g_i + Σ_f (f / x_i)(∂ log f / ∂ log x_k - δ_ik)` over the signed flows `f` of species
`i` (growth, self-regulation, gains from prey, losses to predators), with `g_i` its per capita
growth rate, zero at the equilibrium; then `J_ik = J̃_ik x_i / x_k`.
"""
function community_matrix(m::ResponseModel, x::AbstractVector = m.x)
    S = length(m.x)
    el = elasticities(m, x)
    T = eltype(el.F)
    Jr = zeros(T, S, S)
    g = response_rhs!(zeros(T, S), x, m, 0.0) ./ x
    for i in 1:S
        Jr[i, i] += g[i]
        Jr[i, i] += el.growth[i] / x[i] * (el.growth_elasticity[i] - 1)
        Jr[i, i] += el.self[i] / x[i] * (el.self_elasticity[i] - 1)
    end
    for l in eachindex(el.F)
        i, j = el.prey[l], el.predator[l]
        for k in 1:S
            Jr[i, k] -= el.F[l] / x[i] * (el.link[k, l] - (k == i))
            Jr[j, k] += m.e[l] * el.F[l] / x[j] * (el.link[k, l] - (k == j))
        end
    end
    return Jr .* x ./ x'
end

"""
    handling_fractions(m::ResponseModel, x = m.x)

The fraction of its maximum feeding rate at which each predator feeds at the densities `x`,
`h_j Z_j / (1 + h_j Z_j + c_j x_j)`; 0 for species that eat nothing.
"""
function handling_fractions(m::ResponseModel, x::AbstractVector)
    τ = zeros(promote_type(eltype(x), eltype(m.a)), length(m.x))
    for q in 1:(length(m.starts) - 1)
        lo, hi = m.starts[q], m.starts[q + 1] - 1
        j = m.predator[lo]
        Z = sum(m.a[l] * _power(x[m.prey[l]], m.b[j]) for l in lo:hi)
        τ[j] = m.h[j] * Z / (1 + m.h[j] * Z + m.c[j] * x[j])
    end
    return τ
end

handling_fractions(m::ResponseModel) = handling_fractions(m, m.x)

"""
    response_problem(m::ResponseModel, x0, tspan)

The `ODEProblem` of the model `m` from `x0` over `tspan` (load SciMLBase.jl to enable this
method). It has no analytic Jacobian: stiff solvers differentiate [`response_rhs!`](@ref), which
takes dual numbers.
"""
function response_problem end

"""
    response_dynamics(alg, m::ResponseModel, x0, tspan; extinction_threshold = 1e-9, kwargs...)

Integrate the model `m` from `x0` over `tspan` with the SciML solver `alg`, with extinctions as in
[`lotka_volterra_dynamics`](@ref), and the same named tuple as the result (load SciMLBase.jl to
enable this method).
"""
function response_dynamics end

