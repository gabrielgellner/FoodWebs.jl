# # Modularity
# The modularity of partitions of webs and weight matrices in the density, predator and prey
# views and with signed weights, and symmetric pair weights of community matrices. As
# elsewhere, `W[i, j]` is the link from prey `i` to predator `j`: 1 or 0 in a web, or a
# non-negative weight such as an energy flux. Cannibalistic links are left out.

"""
    web_modularity(W, groups; view = :density, directed = true, γ = 1, signed = false)

The modularity of the partition `groups` (one label per species) of the web or non-negative
weight matrix `W`, where `W[i, j]` is the link from prey `i` to predator `j`, such as an energy
flux. Cannibalistic links (the diagonal) are left out. Guimerà et al. (2010) define compartments
in three ways, chosen by `view`.

`view = :density`, species densely linked to each other. With `directed = true`, the directed
modularity of Leicht & Newman (2008), weighted as in Arenas et al. (2007),

    Q = (1/W) Σ_ij [W_ij − γ s_i^out s_j^in / W] δ(g_i, g_j),

where `s_i^out = Σ_j W_ij`, `s_j^in = Σ_i W_ij` and `W = Σ_ij W_ij`; `Q` is the same for `W` and its
transpose, so the direction convention does not matter. With `directed = false`, the modularity
of Newman & Girvan (2004) on the undirected web `W + Wᵀ`,

    Q = (1/2m) Σ_ij [A_ij − γ k_i k_j / 2m] δ(g_i, g_j),

in which each link counts once, so that two species that eat each other are joined by two links.

`view = :predator`, species that share many prey, and `view = :prey`, species that share many
predators: the bipartite modularity of Guimerà, Sales-Pardo & Amaral (2007), with each prey's set
of predators (or each predator's set of prey) as a team,

    M = Σ_s [ Σ_{i ≠ j ∈ s} c_ij / Σ_a m_a(m_a − 1) − γ Σ_{i ≠ j ∈ s} t_i t_j / L² ],

where `c_ij` counts the prey (predators) that `i` and `j` share, `t_i` the prey (predators) of
`i`, `m_a` the predators of prey `a` (the prey of predator `a`) and `L` the links. The two views
differ for a web and agree for a symmetric one. These views need a binary web and ignore
`directed`.

`signed = true` (density view) allows negative weights, such as the signed pair weights of
[`pair_weights`](@ref), with the signed modularity of Gómez, Jensen & Arenas (2009),

    Q = (1/(W⁺ + W⁻)) Σ_ij [W_ij − γ (s⁺_i^out s⁺_j^in / W⁺ − s⁻_i^out s⁻_j^in / W⁻)] δ(g_i, g_j),

with `s⁺`, `W⁺` and `s⁻`, `W⁻` the strengths and totals of the positive and negative parts. It
rewards positive weights within groups and negative weights between them, and equals
`(W⁺ Q⁺ − W⁻ Q⁻) / (W⁺ + W⁻)` for the modularities `Q⁺` and `Q⁻` of the two parts; without negative
weights it is the modularity above.

`γ` is the resolution of Reichardt & Bornholdt (2006): larger values favour smaller groups. `Q`
is 0 for a single group in the density view and for a web without links.

Leicht, E. A. & Newman, M. E. J. Community structure in directed networks. Phys. Rev. Lett. 100,
118703 (2008). Arenas, A., Duch, J., Fernández, A. & Gómez, S. Size reduction of complex networks
preserving modularity. New J. Phys. 9, 176 (2007). Newman, M. E. J. & Girvan, M. Finding and
evaluating community structure in networks. Phys. Rev. E 69, 026113 (2004). Gómez, S., Jensen, P.
& Arenas, A. Analysis of community structure in networks of correlated data. Phys. Rev. E 80,
016114 (2009). Guimerà, R.,
Sales-Pardo, M. & Amaral, L. A. N. Module identification in bipartite and directed networks.
Phys. Rev. E 76, 036102 (2007). Guimerà, R. et al. Origin of compartmentalization in food webs.
Ecology 91, 2941–2951 (2010). Reichardt, J. & Bornholdt, S. Statistical mechanics of community
detection. Phys. Rev. E 74, 016110 (2006).
"""
function web_modularity(
        W::AbstractMatrix, groups::AbstractVector; view::Symbol = :density, directed::Bool = true, γ::Real = 1,
        signed::Bool = false
    )
    S = LinearAlgebra.checksquare(W)
    check_groups(groups, S)
    γ >= 0 || throw(ArgumentError("the resolution γ must be non-negative, got $γ"))
    return partition_modularity(modularity_objective(W, view, directed, γ; signed), groups)
end

# The links of W without the diagonal, as `w + wᵀ` when undirected
function link_weights(W::AbstractMatrix, directed::Bool)
    w = offdiagonal(W)
    all(>=(0), w) || throw(ArgumentError("weights must be non-negative"))
    return directed ? w : w + w'
end

# Every modularity here has the form Q = (1/T) Σ_ij [w_ij − Σ_t κ_t so_t,i si_t,j] δ(g_i, g_j) + offset,
# a sum of null terms t with coefficients κ_t, and T the total weight (Σ w, or W⁺ + W⁻ when signed). The density view uses the link weights and their row and column sums. The role
# views use the shared prey or predators c_ij and the prey or predator counts t_i: with
# K = Σ_a m_a(m_a − 1) = Σ c_ij, the bipartite modularity is this form with γ K² / L² in place of
# γ, plus the terms i = j of the null that it leaves out, γ Σ t_i² / L², which do not depend on the
# partition. Searches use (w, so, si, γ); the offset only corrects the value reported.
function modularity_objective(W::AbstractMatrix, view::Symbol, directed::Bool, γ::Real; signed::Bool = false)
    if signed
        view === :density || throw(ArgumentError("signed modularity is defined for the density view only"))
        return signed_objective(W, directed, γ)
    end
    view === :density && return density_objective(link_weights(W, directed), γ)
    view in (:predator, :prey) || throw(ArgumentError("view must be :density, :predator or :prey, given :$view"))
    a = link_weights(W, true)
    isbinary(a) || throw(ArgumentError("the $view view needs a binary web"))
    # teams are the rows of `members`, members the columns: for the predator view each prey's
    # predators, for the prey view each predator's prey
    members = view === :predator ? a : Matrix(a')
    S = size(a, 1)
    c = [i == j ? 0.0 : sum(members[:, i] .* members[:, j]) for i in 1:S, j in 1:S]
    t = vec(sum(members; dims = 1))
    L, K = sum(t), sum(c)
    (L == 0 || K == 0) && return (; w = c, total = K, terms = Tuple{Float64, Vector{Float64}, Vector{Float64}}[], offset = 0.0, refine = true)
    return (; w = c, total = K, terms = [(γ * K / L^2, t, t)], offset = γ * sum(abs2, t) / L^2, refine = true)
end

# The density view: one null term γ s_i^out s_j^in / W
function density_objective(w::AbstractMatrix, γ::Real)
    W = sum(w)
    terms = W > 0 ? [(γ / W, vec(sum(w; dims = 2)), vec(sum(w; dims = 1)))] : Tuple{Float64, Vector{Float64}, Vector{Float64}}[]
    return (; w, total = W, terms, offset = 0.0, refine = true)
end

# Signed modularity (Gómez, Jensen & Arenas 2009): with w⁺ and w⁻ the positive and negative parts,
# Q = (1/(W⁺ + W⁻)) Σ [w_ij − γ (s⁺_i^out s⁺_j^in / W⁺ − s⁻_i^out s⁻_j^in / W⁻)] δ(g_i, g_j). Splitting a
# group into unlinked pieces can lower it, through the negative term, so groups are not refined.
function signed_objective(W::AbstractMatrix, directed::Bool, γ::Real)
    w = offdiagonal(W)
    # the positive and negative parts, each made undirected on its own so that a pair with
    # entries of opposite sign keeps both
    plus, minus = max.(w, 0.0), max.(-w, 0.0)
    directed || (plus = plus + plus'; minus = minus + minus')
    w = plus - minus
    terms = Tuple{Float64, Vector{Float64}, Vector{Float64}}[]
    Wp, Wm = sum(plus), sum(minus)
    Wp > 0 && push!(terms, (γ / Wp, vec(sum(plus; dims = 2)), vec(sum(plus; dims = 1))))
    Wm > 0 && push!(terms, (-γ / Wm, vec(sum(minus; dims = 2)), vec(sum(minus; dims = 1))))
    return (; w, total = Wp + Wm, terms, offset = 0.0, refine = false)
end

# Q of a partition for an objective
function partition_modularity(obj, groups::AbstractVector)
    (; w, total, terms, offset) = obj
    S = size(w, 1)
    total == 0 && return 0.0
    Q = 0.0
    for j in 1:S, i in 1:S
        groups[i] == groups[j] || continue
        Q += w[i, j] - sum((κ * so[i] * si[j] for (κ, so, si) in terms); init = 0.0)
    end
    return Q / total + offset
end

"""
    pair_weights(J; method = :geometric)

Symmetric weights for the pairs of species of a community (Jacobian) matrix `J`,
for [`web_modularity`](@ref), [`compartments`](@ref) and [`modularity_zscore`](@ref). Modularity
needs non-negative weights, and the signed entries of `J` do not give them: a predator–prey pair
has one negative and one positive entry, and their sum `J_ij + J_ji` cancels strong trophic
links. The weight of the pair `(i, j)` is

- `method = :geometric`: `√|J_ij J_ji|`, unchanged by rescaling the abundance units of any
  species (`J → D J D⁻¹` for diagonal `D`), as for feasible communities `J = diag(x) A`; a pair
  with only one nonzero entry, such as a donor-controlled link, gets weight 0;
- `method = :sum`: `|J_ij| + |J_ji|`, which keeps one-way pairs and reduces to the binary web
  when every magnitude is equal;
- `method = :signed`: `sign(J_ij J_ji) √|J_ij J_ji|`, negative for predator–prey pairs and positive
  for competition and mutualism, for signed modularity (`signed = true`), which then groups
  competitors and mutualists and separates predators from their prey.

The sign of `J_ij J_ji` tells predator–prey pairs (negative) from competition and mutualism
(positive); [`block_structure`](@ref) counts them by block. Neither weight has been evaluated
in the literature as a basis for compartments.
"""
function pair_weights(J::AbstractMatrix{<:Real}; method::Symbol = :geometric)
    S = LinearAlgebra.checksquare(J)
    weight = if method === :geometric
        (a, b) -> sqrt(abs(a * b))
    elseif method === :sum
        (a, b) -> abs(a) + abs(b)
    elseif method === :signed
        (a, b) -> sign(a * b) * sqrt(abs(a * b))
    else
        throw(ArgumentError("method must be :geometric, :sum or :signed, given :$method"))
    end
    return [i == j ? 0.0 : float(weight(J[i, j], J[j, i])) for i in 1:S, j in 1:S]
end
