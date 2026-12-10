# # Partition search
# Partitions of high modularity by Louvain and by simulated annealing, their consensus, and
# modularity z-scores against rewired, shuffled and structural null webs.

"""
    compartments([rng], W; view = :density, directed = true, γ = 1, signed = false, method = :louvain,
                 runs = 10, threshold = 0.5)

A partition of the species of the web or non-negative weight matrix `W` (`W[i, j]` the link from
prey `i` to predator `j`) of high modularity, as scored by [`web_modularity`](@ref) with the same
`view`, `directed`, `γ` and `signed`. Returns a named tuple:

- `groups`: the consensus partition, labelled `1, 2, …` in order of first appearance;
- `modularity`: its modularity;
- `best`: the partition of highest modularity among the searches, labelled the same way;
- `run_modularity`: the modularity of each of the `runs` independent searches;
- `coassignment`: the fraction of those searches that put each pair of species in one group.

Each search uses `method`:

- `:louvain`, the Louvain method (Blondel et al. 2008), in its directed form (Dugué & Perez 2015)
  when `directed = true`, fast enough for any web;
- `:annealing`, simulated annealing (Guimerà & Amaral 2005), with moves of single species and
  merges of groups, followed by a greedy pass; slower, and a check on the Louvain result.

After each search, groups that fall apart into unlinked pieces are split, which never lowers the
modularity, so that every group is connected (in the predator and prey views, through shared prey
or predators); signed modularity can fall when a group is split, so its groups are not refined.
For signed modularity, Louvain can stop a few percent short of the best partition; use
`method = :annealing`. Many partitions have nearly the highest modularity
(Good, de Montjoye & Clauset 2010), so `compartments` combines the searches by consensus
clustering (Lancichinetti & Fortunato 2012): it keeps the pairs that at least `threshold` of the
searches put together, searches that co-assignment matrix again, and repeats until every search
agrees. If they still disagree after 20 rounds, the partition of highest modularity among the last
searches is returned. The spread of `run_modularity` and the entries of `coassignment` between 0
and 1 show how well defined the compartments are. On weakly modular webs the searches disagree,
and the consensus, which keeps what they share, can score well below `best`. On the bundled webs
small enough to solve exactly (10 cases), the best of 10 searches came within 0.005 of the maximum
modularity by either method, and within 0.001 by the better of the two.

Blondel, V. D., Guillaume, J.-L., Lambiotte, R. & Lefebvre, E. Fast unfolding of communities in
large networks. J. Stat. Mech. P10008 (2008). Dugué, N. & Perez, A. Directed Louvain: maximizing
modularity in directed networks. hal-01231784 (2015). Guimerà, R. & Amaral, L. A. N. Functional
cartography of complex metabolic networks. Nature 433, 895–900 (2005). Good, B. H., de
Montjoye, Y.-A. & Clauset, A. Performance of modularity maximization in practical contexts. Phys.
Rev. E 81, 046106 (2010). Lancichinetti, A. & Fortunato, S. Consensus clustering in complex
networks. Sci. Rep. 2, 336 (2012).
"""
function compartments(
        rng::AbstractRNG, W::AbstractMatrix; view::Symbol = :density, directed::Bool = true, γ::Real = 1,
        signed::Bool = false, method::Symbol = :louvain, runs::Integer = 10, threshold::Real = 0.5
    )
    γ >= 0 || throw(ArgumentError("the resolution γ must be non-negative, got $γ"))
    method in (:louvain, :annealing) || throw(ArgumentError("method must be :louvain or :annealing, given :$method"))
    runs >= 1 || throw(ArgumentError("runs must be at least 1"))
    0 < threshold <= 1 || throw(ArgumentError("threshold must be in (0, 1], got $threshold"))
    obj = modularity_objective(W, view, directed, γ; signed)
    refine(o, g) = o.refine ? connected_groups(o.w, g) : g
    search(o) = refine(o, method === :louvain ? louvain_groups(rng, o) : annealed_groups(rng, o))
    first_round = [search(obj) for _ in 1:runs]
    run_modularity = [partition_modularity(obj, g) for g in first_round]
    coassignment = coassignment_matrix(first_round)
    partitions = first_round
    groups = nothing
    for _ in 1:20
        D = coassignment_matrix(partitions)
        S = size(D, 1)
        kept = [i != j && D[i, j] >= threshold ? D[i, j] : 0.0 for i in 1:S, j in 1:S]
        if isbinary(kept)
            groups = connected_groups(kept, collect(1:S); merge = true)
            break
        end
        partitions = [search(density_objective(kept, 1)) for _ in 1:runs]
    end
    groups === nothing && (groups = partitions[argmax([partition_modularity(obj, g) for g in partitions])])
    # the searches of the co-assignment matrix can join species that no link of `w` connects
    groups = relabel(refine(obj, groups))
    best = relabel(first_round[argmax(run_modularity)])
    return (; groups, modularity = partition_modularity(obj, groups), best, run_modularity, coassignment)
end
compartments(W::AbstractMatrix; kwargs...) = compartments(Random.default_rng(), W; kwargs...)

# the fraction of partitions that put each pair of species in one group
function coassignment_matrix(partitions)
    S = length(first(partitions))
    return [count(g -> g[i] == g[j], partitions) / length(partitions) for i in 1:S, j in 1:S]
end

# Split each group into the pieces joined by links; with `merge = true`, start from singletons
# and join every linked pair instead, giving the connected components of `w`
function connected_groups(w::AbstractMatrix, groups::AbstractVector; merge::Bool = false)
    S = size(w, 1)
    label = zeros(Int, S)
    next = 0
    for start in 1:S
        label[start] == 0 || continue
        next += 1
        label[start] = next
        stack = [start]
        while !isempty(stack)
            v = pop!(stack)
            for u in 1:S
                (label[u] == 0 && (w[v, u] > 0 || w[u, v] > 0)) || continue
                (merge || groups[u] == groups[v]) || continue
                label[u] = next
                push!(stack, u)
            end
        end
    end
    return label
end

# The change in Q from moving species `v` to group `b`. Moving `v` from group `a` to `b` changes
# the weight inside groups by `L_v(b) − L_v(a)`, with `L_v(c)` the weight between `v` and the
# other members of `c` in both directions (a weight on the diagonal moves with `v`), and the
# expected weight by `γ/W [so_v (G_in(b) − G_in(a) + si_v) + si_v (G_out(b) − G_out(a) + so_v)]`,
# where `G_out` and `G_in` are the groups' total out- and in-weights.
struct ModularityState{M <: AbstractMatrix{Float64}}
    w::M
    total::Float64
    # each null term t: its coefficient κ[t] and species vectors so[:, t], si[:, t]
    κ::Vector{Float64}
    so::Matrix{Float64}
    si::Matrix{Float64}
    groups::Vector{Int}
    # each species' linked species and the weight between them in both directions
    neighbors::Vector{Vector{Int}}
    weights::Vector{Vector{Float64}}
    # the members of each group, each species' index in its group's list, and the nonempty
    # groups in increasing order
    members::Vector{Vector{Int}}
    position::Vector{Int}
    occupied::Vector{Int}
    # group sums of so and si for each term
    Gout::Matrix{Float64}
    Gin::Matrix{Float64}
end
function ModularityState(w::AbstractMatrix{Float64}, terms, groups::AbstractVector{<:Integer}; total::Real)
    S = size(w, 1)
    n = length(terms)
    κ, so, si = zeros(n), zeros(S, n), zeros(S, n)
    for (t, (coefficient, outgoing, incoming)) in enumerate(terms)
        κ[t] = coefficient
        so[:, t] .= outgoing
        si[:, t] .= incoming
    end
    neighbors = [Int[] for _ in 1:S]
    weights = [Float64[] for _ in 1:S]
    for v in 1:S, u in 1:S
        u != v && (w[v, u] != 0 || w[u, v] != 0) || continue
        push!(neighbors[v], u)
        push!(weights[v], w[v, u] + w[u, v])
    end
    members = [Int[] for _ in 1:S]
    position = zeros(Int, S)
    Gout, Gin = zeros(S, n), zeros(S, n)
    for v in 1:S
        push!(members[groups[v]], v)
        position[v] = length(members[groups[v]])
        Gout[groups[v], :] .+= so[v, :]
        Gin[groups[v], :] .+= si[v, :]
    end
    occupied = [c for c in 1:S if !isempty(members[c])]
    return ModularityState(w, Float64(total), κ, so, si, collect(groups), neighbors, weights, members, position, occupied, Gout, Gin)
end

function move_gain(st::ModularityState, v, b)
    a = st.groups[v]
    a == b && return 0.0
    links = 0.0
    for (u, x) in zip(st.neighbors[v], st.weights[v])
        c = st.groups[u]
        links += c == b ? x : c == a ? -x : 0.0
    end
    expected = 0.0
    for t in eachindex(st.κ)
        so, si = st.so[v, t], st.si[v, t]
        expected += st.κ[t] * (so * (st.Gin[b, t] - st.Gin[a, t] + si) + si * (st.Gout[b, t] - st.Gout[a, t] + so))
    end
    return (links - expected) / st.total
end
function move!(st::ModularityState, v, b)
    a = st.groups[v]
    a == b && return nothing
    # take v out of a's list by moving the last member into its place
    from = st.members[a]
    last = pop!(from)
    if last != v
        from[st.position[v]] = last
        st.position[last] = st.position[v]
    end
    isempty(from) && deleteat!(st.occupied, searchsortedfirst(st.occupied, a))
    to = st.members[b]
    isempty(to) && insert!(st.occupied, searchsortedfirst(st.occupied, b), b)
    push!(to, v)
    st.position[v] = length(to)
    for t in eachindex(st.κ)
        st.Gout[a, t] -= st.so[v, t]
        st.Gin[a, t] -= st.si[v, t]
        st.Gout[b, t] += st.so[v, t]
        st.Gin[b, t] += st.si[v, t]
    end
    st.groups[v] = b
    return nothing
end
empty_group(st::ModularityState) = findfirst(isempty, st.members)

# The change in Q from merging group `b` into group `a`: the weight between them less its
# expected value, with the weight summed over the links of the smaller group
function merge_gain(st::ModularityState, a, b)
    small, other = length(st.members[a]) <= length(st.members[b]) ? (a, b) : (b, a)
    links = 0.0
    for v in st.members[small]
        for (u, x) in zip(st.neighbors[v], st.weights[v])
            st.groups[u] == other && (links += x)
        end
    end
    expected = 0.0
    for t in eachindex(st.κ)
        expected += st.κ[t] * (st.Gout[a, t] * st.Gin[b, t] + st.Gout[b, t] * st.Gin[a, t])
    end
    return (links - expected) / st.total
end
function merge!(st::ModularityState, a, b)
    while !isempty(st.members[b])
        move!(st, last(st.members[b]), a)
    end
    return nothing
end

# Greedy moves of single species, in random order, to the group of a linked species (or, with
# `new_groups`, to a new group) that raises Q most, until no move raises it
function greedy_moves!(rng::AbstractRNG, st::ModularityState; new_groups::Bool = false)
    S = length(st.groups)
    improved = true
    while improved
        improved = false
        for v in Random.shuffle(rng, 1:S)
            targets = unique(st.groups[u] for u in st.neighbors[v])
            if new_groups
                c = empty_group(st)
                c === nothing || push!(targets, c)
            end
            isempty(targets) && continue
            gains = [move_gain(st, v, b) for b in targets]
            k = argmax(gains)
            if gains[k] > 1.0e-12
                move!(st, v, targets[k])
                improved = true
            end
        end
    end
    return st
end

# The Louvain method (Blondel et al. 2008), in the directed form of Dugué & Perez (2015) when `w`
# is asymmetric: greedy moves of single species, then the groups become the species of a smaller
# weight matrix that keeps the weight inside each group on its diagonal, until no move is made;
# then greedy moves of single species from the final partition
function louvain_groups(rng::AbstractRNG, obj)
    S = size(obj.w, 1)
    all(iszero, obj.w) && return collect(1:S)
    assignment = collect(1:S)
    current, terms = Matrix{Float64}(obj.w), obj.terms
    while true
        n = size(current, 1)
        st = greedy_moves!(rng, ModularityState(current, terms, collect(1:n); obj.total))
        groups = relabel(st.groups)
        k = maximum(groups)
        k == n && break
        assignment = groups[assignment]
        aggregated = zeros(k, k)
        for i in 1:n, j in 1:n
            aggregated[groups[i], groups[j]] += current[i, j]
        end
        terms = [(κ, [sum(so[groups .== r]) for r in 1:k], [sum(si[groups .== r]) for r in 1:k]) for (κ, so, si) in terms]
        current = aggregated
    end
    # moves of single species from the final partition, which the moves of aggregated groups
    # cannot make
    return greedy_moves!(rng, ModularityState(Matrix{Float64}(obj.w), obj.terms, assignment; obj.total); new_groups = true).groups
end

# Simulated annealing of modularity (Guimerà & Amaral 2005): Metropolis moves of single species
# to the group of a linked species or to a new group, and merges of two groups, under geometric
# cooling from a temperature of about the change in Q of one link, then greedy moves from the
# best partition found
function annealed_groups(rng::AbstractRNG, obj; cooling::Real = 0.98, sweeps::Integer = 20)
    w, total = obj.w, obj.total
    S = size(w, 1)
    total == 0 && return collect(1:S)
    st = ModularityState(Matrix{Float64}(w), obj.terms, collect(1:S); total)
    Q = partition_modularity((; w = st.w, total, terms = obj.terms, offset = 0.0), st.groups)
    best, bestQ = copy(st.groups), Q
    T = 1 / total
    while T > 1.0e-4 / total
        for _ in 1:(sweeps * S)
            v = rand(rng, 1:S)
            linked = st.neighbors[v]
            b = if !isempty(linked) && rand(rng) < 0.8
                st.groups[rand(rng, linked)]
            else
                something(empty_group(st), st.groups[v])
            end
            ΔQ = move_gain(st, v, b)
            if ΔQ > 0 || rand(rng) < exp(ΔQ / T)
                move!(st, v, b)
                Q += ΔQ
            end
        end
        for _ in 1:S
            length(st.occupied) < 2 && break
            a, b = rand(rng, st.occupied), rand(rng, st.occupied)
            a == b && continue
            ΔQ = merge_gain(st, a, b)
            if ΔQ > 0 || rand(rng) < exp(ΔQ / T)
                merge!(st, a, b)
                Q += ΔQ
            end
        end
        Q > bestQ && (copyto!(best, st.groups); bestQ = Q)
        T *= cooling
    end
    return greedy_moves!(rng, ModularityState(st.w, obj.terms, best; total); new_groups = true).groups
end

"""
    modularity_zscore([rng], web; null = :rewire, samples = 100, swaps = 10 * L, view = :density,
                      directed = true, γ = 1, method = :louvain, runs = 5)

How much more modular `web` is than webs from a null model, with the modularity of
each web, in the `view` of [`web_modularity`](@ref), the highest found by [`compartments`](@ref)
in `runs` searches by `method`. Random webs
have high modularity from fluctuations alone (Guimerà, Sales-Pardo & Amaral 2004), so the same
search runs on every null web: comparing null webs on the partition found for `web` would bias
the test towards significance.

- `null = :rewire`: [`rewire_links`](@ref) with `swaps` swaps, keeping each species' numbers of
  prey and predators and of one-way and two-way links;
- `null = :shuffle`: the weights of a weight matrix, such as [`pair_weights`](@ref) of a
  community matrix, permuted at random among its links (among pairs when it is symmetric),
  keeping the topology; this tests whether the strengths are arranged in compartments beyond
  what the topology gives;
- `null = f`, a function `f(rng, S, C)` returning a web with `S` species and connectance about `C`,
  such as `niche_network`, `cascade_network` or `(rng, S, C) -> generalized_niche_network(rng, S,
  C, 0.6)`: a structural model at the species richness and connectance of `web`. Guimerà et al.
  (2010) found that empirical food webs are no more modular than the generalized niche model.

Returns a named tuple: the `observed` modularity and its partition `groups`, the modularity of
each null web `null_modularity`, their `mean` and `sd`, `z = (observed − mean) / sd` (`NaN` when
`sd` is 0), and `p`, the fraction of null webs at least as modular as `web`.

Guimerà, R., Sales-Pardo, M. & Amaral, L. A. N. Modularity from fluctuations in random graphs and
complex networks. Phys. Rev. E 70, 025101 (2004). Guimerà, R. et al. Origin of
compartmentalization in food webs. Ecology 91, 2941–2951 (2010).
"""
function modularity_zscore(
        rng::AbstractRNG, web::AbstractMatrix; null = :rewire, samples::Integer = 100,
        swaps::Integer = 10 * count(!iszero, web), view::Symbol = :density, directed::Bool = true, γ::Real = 1,
        method::Symbol = :louvain, runs::Integer = 5
    )
    samples >= 2 || throw(ArgumentError("samples must be at least 2"))
    S = LinearAlgebra.checksquare(web)
    binary = isbinary(web)
    null === :shuffle || binary ||
        throw(ArgumentError("the $null null generates binary webs, so it needs a binary web; use null = :shuffle for weights"))
    draw = if null === :rewire
        () -> rewire_links(rng, web; swaps)
    elseif null === :shuffle
        () -> shuffle_weights(rng, web)
    elseif null isa Function
        C = connectance(web)
        () -> null(rng, S, C)
    else
        throw(ArgumentError("null must be :rewire, :shuffle or a function (rng, S, C) -> web, given $null"))
    end
    best(W) = compartments(rng, W; view, directed, γ, method, runs)
    found = best(web)
    observed = maximum(found.run_modularity)
    null_modularity = [maximum(best(draw()).run_modularity) for _ in 1:samples]
    μ, σ = mean(null_modularity), std(null_modularity)
    z = σ > 0 ? (observed - μ) / σ : NaN
    p = count(>=(observed), null_modularity) / samples
    return (; observed, groups = found.best, null_modularity, mean = μ, sd = σ, z, p)
end
modularity_zscore(web::AbstractMatrix; kwargs...) = modularity_zscore(Random.default_rng(), web; kwargs...)

"""
    shuffle_weights([rng], W)

A copy of the weight matrix `W` with its nonzero off-diagonal weights permuted at random among
the same positions, keeping which species interact. When `W` is symmetric, as for
[`pair_weights`](@ref), the weights are permuted among pairs so that the copy stays symmetric.
The diagonal is kept. The null model of `modularity_zscore(...; null = :shuffle)`.
"""
function shuffle_weights(rng::AbstractRNG, W::AbstractMatrix)
    S = LinearAlgebra.checksquare(W)
    shuffled = Matrix{Float64}(W)
    if W == W'
        positions = [(i, j) for i in 1:S for j in (i + 1):S if W[i, j] != 0]
        values = Random.shuffle(rng, [float(W[i, j]) for (i, j) in positions])
        for ((i, j), v) in zip(positions, values)
            shuffled[i, j] = shuffled[j, i] = v
        end
    else
        positions = [(i, j) for i in 1:S for j in 1:S if i != j && W[i, j] != 0]
        values = Random.shuffle(rng, [float(W[i, j]) for (i, j) in positions])
        for ((i, j), v) in zip(positions, values)
            shuffled[i, j] = v
        end
    end
    return shuffled
end
shuffle_weights(W::AbstractMatrix) = shuffle_weights(Random.default_rng(), W)
