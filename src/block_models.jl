# # Block models
# The group model of binary webs and a weighted block model of community or flux matrices
# (stochastic block models), fitted by simulated annealing of their log-likelihood.

"""
    group_model(web, groups)

The group model of Allesina & Pascual (2009) for the partition `groups` of the binary `web`
(`web[i, j]` the link from prey `i` to predator `j`): a directed stochastic block model in which a
species of group `r` is eaten by a species of group `s` with probability `p[r, s]`, independently
for each of the `S²` ordered pairs (cannibalism included, as in the connectance `L / S²`). Returns
a named tuple with the maximum likelihood probabilities `p[r, s] = L_rs / (S_r S_s)`, groups in
order of first appearance in `groups` (`labels`), the log-likelihood

    log L = Σ_rs [L_rs log p_rs + (S_r S_s − L_rs) log(1 − p_rs)],

with `0 log 0 = 0`, the Akaike information criterion of the paper, `AIC = 2k² + 2S − 2 log L`
for `k` groups, and the integrated classification likelihood of Daudin, Picard & Robin (2008),

    ICL = log L + Σ_r S_r log(S_r / S) − (k² / 2) log S² − ((k − 1) / 2) log S,

which also counts the assignment of species to groups. Dense blocks on the diagonal of `p` are compartments; dense blocks off it are
groups of species that eat the same prey or are eaten by the same predators, such as trophic
guilds, which modularity does not detect. Degree correction (Karrer & Newman 2011) is not
included.

Allesina, S. & Pascual, M. Food web models: a plea for groups. Ecol. Lett. 12, 652–662 (2009).
Daudin, J.-J., Picard, F. & Robin, S. A mixture model for random graphs. Stat. Comput. 18,
173–183 (2008).
"""
function group_model(web::AbstractMatrix, groups::AbstractVector)
    S = LinearAlgebra.checksquare(web)
    check_groups(groups, S)
    isbinary(web) || throw(ArgumentError("the group model needs a binary web"))
    labels = unique(groups)
    g = relabel(groups)
    k = length(labels)
    n = [count(==(r), g) for r in 1:k]
    L = zeros(Int, k, k)
    for i in 1:S, j in 1:S
        web[i, j] != 0 && (L[g[i], g[j]] += 1)
    end
    p = [L[r, s] / (n[r] * n[s]) for r in 1:k, s in 1:k]
    loglik = sum(block_loglik(L[r, s], n[r] * n[s]) for r in 1:k, s in 1:k)
    # the complete-data log-likelihood adds the group assignments, with proportions n_r / S
    icl = loglik + sum(xlogx(n[r]) for r in 1:k) - xlogx(S) - k^2 / 2 * log(S^2) - (k - 1) / 2 * log(S)
    return (; labels, p, loglik, aic = 2k^2 + 2S - 2loglik, icl)
end

# The maximized log-likelihood of `l` links among `m` ordered pairs, with 0 log 0 = 0
xlogx(x) = x > 0 ? x * log(x) : 0.0
block_loglik(l, m) = m == 0 ? 0.0 : xlogx(l) + xlogx(m - l) - xlogx(m)

"""
    fit_group_model([rng], web; k = 1:min(S, 10), criterion = :icl, runs = 5, cooling = 0.98, sweeps = 20)

The partition of the binary `web` into `k` groups of highest likelihood under the
[`group_model`](@ref), or, for a range of `k`, the one chosen by `criterion`: the highest ICL
(`:icl`, the default) or the lowest AIC (`:aic`, the criterion of Allesina & Pascual 2009). The
AIC of the paper charges `2k²` for the probabilities but nothing for choosing the partition, whose
`2S` term is the same for every `k`, so a search over partitions fits noise: on random webs it
keeps adding groups. The ICL counts the assignment of species to groups and selects one group for
a random web, as the R package sbm does. For each `k`, `runs`
searches by simulated annealing, with moves of single species between groups, are followed by
moves that raise the likelihood until none does; the best is kept. Allesina & Pascual (2009) used
a genetic algorithm with hill climbing for the same objective. Returns the named tuple of
`group_model` for the selected partition, with its `groups` (labelled `1, 2, …` in order of first
appearance), its `k`, and `criterion_by_k`, the value of the criterion for the best partition
found for each `k` tried.
"""
function fit_group_model(
        rng::AbstractRNG, web::AbstractMatrix; k = 1:min(size(web, 1), 10), criterion::Symbol = :icl,
        runs::Integer = 5, cooling::Real = 0.98, sweeps::Integer = 20
    )
    criterion in (:icl, :aic) || throw(ArgumentError("criterion must be :icl or :aic, given :$criterion"))
    S = LinearAlgebra.checksquare(web)
    isbinary(web) || throw(ArgumentError("the group model needs a binary web"))
    ks = collect(k)
    all(x -> 1 <= x <= S, ks) || throw(ArgumentError("k must be between 1 and $S"))
    runs >= 1 || throw(ArgumentError("runs must be at least 1"))
    A = Matrix{Int}(web .!= 0)
    # the best partition of each k, with its fit
    best_by_k = map(ks) do kk
        candidates = [anneal_groups_likelihood(rng, A, kk; cooling, sweeps) for _ in 1:runs]
        fits = [group_model(A, c) for c in candidates]
        b = argmax([f.loglik for f in fits])
        (groups = candidates[b], fit = fits[b])
    end
    values = [criterion === :icl ? c.fit.icl : c.fit.aic for c in best_by_k]
    b = criterion === :icl ? argmax(values) : argmin(values)
    groups = relabel(best_by_k[b].groups)
    # relabelling keeps the order of first appearance, so only the labels change
    fit = (; best_by_k[b].fit..., labels = collect(1:maximum(groups)))
    return (; groups, k = maximum(groups), fit..., criterion_by_k = Dict(zip(ks, values)))
end
fit_group_model(web::AbstractMatrix; kwargs...) = fit_group_model(Random.default_rng(), web; kwargs...)

# Simulated annealing of a block model log-likelihood over partitions into k groups, then moves
# that raise it until none does. `state` holds the partition `g`, the group sizes `n`, the
# statistics of each block and its log-likelihood in `terms`. Moving species v from group a to b
# changes only the 4k - 4 blocks in the rows and columns of a and b, by v's links to and from each
# group: `move_gain!(state, v, b)` sums those links by group, computes the new terms of the changed
# blocks into `state.saved` and returns the change in log-likelihood, without moving v, and
# `accept!(state, v, b)` then moves v and stores the new terms. `reset!(state, g)` rebuilds the
# statistics and terms of partition g.
function anneal_partition!(rng::AbstractRNG, state, k::Integer; cooling, sweeps)
    g = state.g
    S = length(g)
    current = 0.0  # log-likelihood relative to the starting partition
    best, bestll = copy(g), current
    T = 1.0
    while T > 1.0e-3
        for _ in 1:(sweeps * S)
            v = rand(rng, 1:S)
            b = rand(rng, 1:k)
            b == g[v] && continue
            Δ = move_gain!(state, v, b)
            if Δ >= 0 || rand(rng) < exp(Δ / T)
                accept!(state, v, b)
                current += Δ
                current > bestll && (copyto!(best, g); bestll = current)
            end
        end
        T *= cooling
    end
    # moves that raise the likelihood, from the best partition found
    reset!(state, best)
    improved = true
    while improved
        improved = false
        for v in Random.shuffle(rng, 1:S), b in 1:k
            b == g[v] && continue
            if move_gain!(state, v, b) > 1.0e-10
                accept!(state, v, b)
                improved = true
            end
        end
    end
    return copy(g)
end

# The blocks (r, s) in the rows and columns of groups a and b are visited in the order of these
# loops, by move_gain! when it saves their new terms and by accept! when it stores them
function move_gain!(state, v, b)
    a = state.g[v]
    sum_links!(state, v)
    k = length(state.n)
    Δ, i = 0.0, 0
    for s in 1:k, r in (a, b)
        Δ += save_moved_term!(state, i += 1, r, s, a, b)
    end
    for r in 1:k, s in (a, b)
        (r == a || r == b) && continue
        Δ += save_moved_term!(state, i += 1, r, s, a, b)
    end
    return Δ
end
function save_moved_term!(state, i, r, s, a, b)
    state.saved[i] = moved_term(state, r, s, a, b)
    return state.saved[i] - state.terms[r, s]
end

function accept!(state, v, b)
    a = state.g[v]
    k = length(state.n)
    i = 0
    for s in 1:k, r in (a, b)
        state.terms[r, s] = state.saved[i += 1]
    end
    for r in 1:k, s in (a, b)
        (r == a || r == b) && continue
        state.terms[r, s] = state.saved[i += 1]
    end
    apply_links!(state, a, b)
    state.n[a] -= 1
    state.n[b] += 1
    state.g[v] = b
    return state
end

# The statistic x of block (r, s) after moving a species from group a to b, given the sums of its
# links to (out) and from (inn) each group and of its link to itself (self)
moved_stat(x, r, s, a, b, out, inn, self) = x - (r == a) * out[s] + (r == b) * out[s] - (s == a) * inn[r] +
    (s == b) * inn[r] + ((r == b && s == b) - (r == a && s == a)) * self
moved_size(n, r, a, b) = n[r] - (r == a) + (r == b)

# Add v's summed links to the blocks of group b and remove them from those of group a; the
# links of v to members of a and b move between blocks of a and b alike
function apply_moved!(X, a, b, out, inn, self)
    k = size(X, 1)
    for s in 1:k
        X[a, s] -= out[s]
        X[b, s] += out[s]
    end
    for r in 1:k
        X[r, a] -= inn[r]
        X[r, b] += inn[r]
    end
    X[a, a] -= self
    X[b, b] += self
    return X
end

# Recompute the term of every block
function refresh_terms!(state)
    k = length(state.n)
    for r in 1:k, s in 1:k
        state.terms[r, s] = block_term(state, r, s)
    end
    return state
end

# The links of each species to (out) and from (in) the others, without self-loops, with the
# value of each link
function link_lists(M::AbstractMatrix, T::Type)
    S = size(M, 1)
    out = [Tuple{Int, T}[(u, T(M[v, u])) for u in 1:S if u != v && M[v, u] != 0] for v in 1:S]
    inn = [Tuple{Int, T}[(u, T(M[u, v])) for u in 1:S if u != v && M[u, v] != 0] for v in 1:S]
    return out, inn
end

# The partition and block statistics of the group model: group sizes n and link counts L, with
# the links of the species being moved summed by group in outL and inL
mutable struct GroupModelState
    g::Vector{Int}
    n::Vector{Int}
    L::Matrix{Int}
    out::Vector{Vector{Tuple{Int, Int}}}
    inn::Vector{Vector{Tuple{Int, Int}}}
    self::Vector{Bool}
    outL::Vector{Int}
    inL::Vector{Int}
    selfL::Int
    terms::Matrix{Float64}
    saved::Vector{Float64}
end
function GroupModelState(A::AbstractMatrix, g::AbstractVector{<:Integer}, k::Integer)
    out, inn = link_lists(A, Int)
    state = GroupModelState(
        collect(g), zeros(Int, k), zeros(Int, k, k), out, inn, [A[v, v] != 0 for v in axes(A, 1)],
        zeros(Int, k), zeros(Int, k), 0, zeros(k, k), zeros(4k)
    )
    return reset!(state, g)
end
function reset!(state::GroupModelState, g)
    copyto!(state.g, g)
    fill!(state.n, 0)
    fill!(state.L, 0)
    for v in eachindex(g)
        state.n[g[v]] += 1
        state.self[v] && (state.L[g[v], g[v]] += 1)
        for (u, _) in state.out[v]
            state.L[g[v], g[u]] += 1
        end
    end
    return refresh_terms!(state)
end
block_term(state::GroupModelState, r, s) = block_loglik(state.L[r, s], state.n[r] * state.n[s])
function sum_links!(state::GroupModelState, v)
    (; g, outL, inL) = state
    fill!(outL, 0)
    fill!(inL, 0)
    for (u, _) in state.out[v]
        outL[g[u]] += 1
    end
    for (u, _) in state.inn[v]
        inL[g[u]] += 1
    end
    state.selfL = state.self[v]
    return state
end
function moved_term(state::GroupModelState, r, s, a, b)
    L = moved_stat(state.L[r, s], r, s, a, b, state.outL, state.inL, state.selfL)
    return block_loglik(L, moved_size(state.n, r, a, b) * moved_size(state.n, s, a, b))
end
apply_links!(state::GroupModelState, a, b) = apply_moved!(state.L, a, b, state.outL, state.inL, state.selfL)

# Simulated annealing of the group model log-likelihood for k groups
function anneal_groups_likelihood(rng::AbstractRNG, A::AbstractMatrix{<:Integer}, k::Integer; cooling, sweeps)
    S = size(A, 1)
    k == 1 && return ones(Int, S)
    state = GroupModelState(A, rand(rng, 1:k, S), k)
    return anneal_partition!(rng, state, k; cooling, sweeps)
end

"""
    block_model(M, groups)

A stochastic block model with normal weights for the off-diagonal entries of a signed matrix `M`,
such as a community matrix, for the partition `groups`: an entry `M[i, j]`, `i` in group `r` and
`j` in group `s`, is nonzero with probability `p[r, s]`, and a nonzero entry is normal with mean
`μ[r, s]` and standard deviation `σ[r, s]`, the inferential counterpart of
[`block_structure`](@ref) and [`block_random_matrix`](@ref) (after the weighted block models of
Aicher, Jacobs & Clauset 2015 and Peixoto 2018). `μ[r, s]` and `μ[s, r]` are separate, so the
effects of predators on prey and of prey on predators have their own means. The diagonal is not
modelled, and the entries are independent: the two entries of a pair, which in a community
matrix are nonzero together, count as two observations, which overstates the evidence for
groups in the pattern of nonzero entries. Returns a named tuple with the `labels` of the groups (in order of first appearance),
`p`, `μ`, `σ`, the log-likelihood and the integrated classification likelihood

    ICL = log L + Σ_r S_r log(S_r / S) − (k² / 2) log m − (2k² / 2) log L − ((k − 1) / 2) log S,

with `m = S(S − 1)` entries and `L` nonzero entries (Daudin, Picard & Robin 2008). The variances
are shrunk towards the variance `s₀²` of all nonzero entries, `σ² = (Σ (x − μ)² + s₀²) / (L_rs + 1)`,
so that blocks of one or two entries have a finite likelihood; blocks without nonzero entries take
`μ = 0` and `σ = s₀`.

Aicher, C., Jacobs, A. Z. & Clauset, A. Learning latent block structure in weighted networks. J.
Complex Netw. 3, 221–248 (2015). Peixoto, T. P. Nonparametric weighted stochastic block models.
Phys. Rev. E 97, 012306 (2018).
"""
function block_model(M::AbstractMatrix{<:Real}, groups::AbstractVector)
    S = LinearAlgebra.checksquare(M)
    check_groups(groups, S)
    labels = unique(groups)
    g = relabel(groups)
    stats = BlockStats(M, g, length(labels))
    fit = block_fit(stats)
    return (; labels, fit...)
end

# Sufficient statistics of the weighted block model: for each block (r, s), the number of
# off-diagonal entries m, of nonzero entries L, and the sum and sum of squares of the nonzero
# entries, with the group sizes n and the variance s0² of all nonzero entries
struct BlockStats
    n::Vector{Int}
    L::Matrix{Int}
    sum::Matrix{Float64}
    sumsq::Matrix{Float64}
    s02::Float64
    S::Int
end
function BlockStats(M::AbstractMatrix, g::AbstractVector{<:Integer}, k::Integer)
    S = size(M, 1)
    n = [count(==(r), g) for r in 1:k]
    L, Σ, Σ2 = zeros(Int, k, k), zeros(k, k), zeros(k, k)
    for i in 1:S, j in 1:S
        (i != j && M[i, j] != 0) || continue
        x = float(M[i, j])
        L[g[i], g[j]] += 1
        Σ[g[i], g[j]] += x
        Σ2[g[i], g[j]] += x^2
    end
    nonzero = [float(M[i, j]) for i in 1:S for j in 1:S if i != j && M[i, j] != 0]
    s02 = length(nonzero) > 1 ? max(mean(abs2, nonzero .- mean(nonzero)), eps()) : 1.0
    return BlockStats(n, L, Σ, Σ2, s02, S)
end

# The maximized log-likelihood of one block, with the shrunk variance
function block_term(L, m, Σ, Σ2, s02)
    m == 0 && return 0.0
    ll = block_loglik(L, m)
    L == 0 && return ll
    μ = Σ / L
    σ2 = (max(Σ2 - L * μ^2, 0.0) + s02) / (L + 1)
    return ll - L / 2 * log(2π * σ2) - (Σ2 - 2μ * Σ + L * μ^2) / (2σ2)
end

function block_fit(stats::BlockStats)
    k = length(stats.n)
    m = [pairs_in(stats.n, r, s) for r in 1:k, s in 1:k]
    p = [m[r, s] > 0 ? stats.L[r, s] / m[r, s] : 0.0 for r in 1:k, s in 1:k]
    μ = [stats.L[r, s] > 0 ? stats.sum[r, s] / stats.L[r, s] : 0.0 for r in 1:k, s in 1:k]
    σ = [
        stats.L[r, s] > 0 ?
            sqrt((max(stats.sumsq[r, s] - stats.L[r, s] * μ[r, s]^2, 0.0) + stats.s02) / (stats.L[r, s] + 1)) :
            sqrt(stats.s02) for r in 1:k, s in 1:k
    ]
    loglik = sum(block_term(stats.L[r, s], m[r, s], stats.sum[r, s], stats.sumsq[r, s], stats.s02) for r in 1:k, s in 1:k)
    S, Ltot = stats.S, sum(stats.L)
    icl = loglik + sum(xlogx(x) for x in stats.n) - xlogx(S) - k^2 / 2 * log(max(S * (S - 1), 1)) -
        k^2 * log(max(Ltot, 1)) - (k - 1) / 2 * log(S)
    return (; p, μ, σ, loglik, icl)
end

"""
    fit_block_model([rng], M; k = 1:min(S, 8), runs = 5, cooling = 0.98, sweeps = 20)

The partition of the species of the signed matrix `M` of highest likelihood under the
[`block_model`](@ref) for each number of groups in `k`, by simulated annealing with moves of single
species followed by moves that raise the likelihood until none does, and the number of groups of
highest ICL. Returns the named tuple of `block_model` for the selected partition, with its
`groups` (labelled `1, 2, …` in order of first appearance), its `k`, and `icl_by_k`.
"""
function fit_block_model(
        rng::AbstractRNG, M::AbstractMatrix{<:Real}; k = 1:min(size(M, 1), 8), runs::Integer = 5,
        cooling::Real = 0.98, sweeps::Integer = 20
    )
    S = LinearAlgebra.checksquare(M)
    ks = collect(k)
    all(x -> 1 <= x <= S, ks) || throw(ArgumentError("k must be between 1 and $S"))
    runs >= 1 || throw(ArgumentError("runs must be at least 1"))
    # the best partition of each k, with its fit
    best_by_k = map(ks) do kk
        candidates = [anneal_block_model(rng, M, kk; cooling, sweeps) for _ in 1:runs]
        fits = [block_model(M, c) for c in candidates]
        b = argmax([f.loglik for f in fits])
        (groups = candidates[b], fit = fits[b])
    end
    icl = [c.fit.icl for c in best_by_k]
    b = argmax(icl)
    groups = relabel(best_by_k[b].groups)
    # relabelling keeps the order of first appearance, so only the labels change
    fit = (; best_by_k[b].fit..., labels = collect(1:maximum(groups)))
    return (; groups, k = maximum(groups), fit..., icl_by_k = Dict(zip(ks, icl)))
end
fit_block_model(M::AbstractMatrix; kwargs...) = fit_block_model(Random.default_rng(), M; kwargs...)

# The partition and block statistics of the weighted block model, with the nonzero off-diagonal
# entries of each species' row (out) and column (in), and those of the species being moved summed
# by group: their number, sum and sum of squares
struct BlockModelState
    g::Vector{Int}
    n::Vector{Int}
    L::Matrix{Int}
    sum::Matrix{Float64}
    sumsq::Matrix{Float64}
    s02::Float64
    out::Vector{Vector{Tuple{Int, Float64}}}
    inn::Vector{Vector{Tuple{Int, Float64}}}
    outL::Vector{Int}
    inL::Vector{Int}
    outΣ::Vector{Float64}
    inΣ::Vector{Float64}
    outΣ2::Vector{Float64}
    inΣ2::Vector{Float64}
    terms::Matrix{Float64}
    saved::Vector{Float64}
end
function BlockModelState(M::AbstractMatrix, g::AbstractVector{<:Integer}, k::Integer)
    out, inn = link_lists(M, Float64)
    s02 = BlockStats(M, g, k).s02
    state = BlockModelState(
        collect(g), zeros(Int, k), zeros(Int, k, k), zeros(k, k), zeros(k, k), s02, out, inn,
        zeros(Int, k), zeros(Int, k), zeros(k), zeros(k), zeros(k), zeros(k), zeros(k, k), zeros(4k)
    )
    return reset!(state, g)
end
function reset!(state::BlockModelState, g)
    copyto!(state.g, g)
    fill!(state.n, 0)
    fill!(state.L, 0)
    fill!(state.sum, 0)
    fill!(state.sumsq, 0)
    for v in eachindex(g)
        state.n[g[v]] += 1
        for (u, x) in state.out[v]
            state.L[g[v], g[u]] += 1
            state.sum[g[v], g[u]] += x
            state.sumsq[g[v], g[u]] += x^2
        end
    end
    return refresh_terms!(state)
end
pairs_in(n, r, s) = r == s ? n[r] * (n[r] - 1) : n[r] * n[s]
block_term(state::BlockModelState, r, s) =
    block_term(state.L[r, s], pairs_in(state.n, r, s), state.sum[r, s], state.sumsq[r, s], state.s02)
function sum_links!(state::BlockModelState, v)
    g = state.g
    fill!(state.outL, 0)
    fill!(state.inL, 0)
    fill!(state.outΣ, 0)
    fill!(state.inΣ, 0)
    fill!(state.outΣ2, 0)
    fill!(state.inΣ2, 0)
    for (u, x) in state.out[v]
        state.outL[g[u]] += 1
        state.outΣ[g[u]] += x
        state.outΣ2[g[u]] += x^2
    end
    for (u, x) in state.inn[v]
        state.inL[g[u]] += 1
        state.inΣ[g[u]] += x
        state.inΣ2[g[u]] += x^2
    end
    return state
end
function moved_term(state::BlockModelState, r, s, a, b)
    L = moved_stat(state.L[r, s], r, s, a, b, state.outL, state.inL, 0)
    Σ = moved_stat(state.sum[r, s], r, s, a, b, state.outΣ, state.inΣ, 0.0)
    Σ2 = moved_stat(state.sumsq[r, s], r, s, a, b, state.outΣ2, state.inΣ2, 0.0)
    n_r, n_s = moved_size(state.n, r, a, b), moved_size(state.n, s, a, b)
    m = r == s ? n_r * (n_r - 1) : n_r * n_s
    return block_term(L, m, Σ, Σ2, state.s02)
end
function apply_links!(state::BlockModelState, a, b)
    apply_moved!(state.L, a, b, state.outL, state.inL, 0)
    apply_moved!(state.sum, a, b, state.outΣ, state.inΣ, 0.0)
    apply_moved!(state.sumsq, a, b, state.outΣ2, state.inΣ2, 0.0)
    return state
end

# Simulated annealing of the weighted block model log-likelihood for k groups
function anneal_block_model(rng::AbstractRNG, M::AbstractMatrix, k::Integer; cooling, sweeps)
    S = size(M, 1)
    k == 1 && return ones(Int, S)
    state = BlockModelState(M, rand(rng, 1:k, S), k)
    return anneal_partition!(rng, state, k; cooling, sweeps)
end
