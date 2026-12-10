using FoodWebs
using Test
using Random: Xoshiro
using Statistics: mean
using Distributions: Uniform
using LinearAlgebra: Diagonal

@testset "modularity by hand" begin
    # two disconnected links, 1 → 2 and 3 → 4: each group holds one link, and the expected
    # number of links inside a group is 1/2, so Q = (1/2)(1/2 + 1/2) = 1/2 directed, and the same
    # undirected
    web = Bool[0 1 0 0; 0 0 0 0; 0 0 0 1; 0 0 0 0]
    @test web_modularity(web, [1, 1, 2, 2]) ≈ 1 / 2
    @test web_modularity(web, [1, 1, 2, 2]; directed = false) ≈ 1 / 2
    # Q is linear in γ: Q = e − γ a with e = 1 and a = 1/2 here
    @test web_modularity(web, [1, 1, 2, 2]; γ = 0) ≈ 1
    @test web_modularity(web, [1, 1, 2, 2]; γ = 2) ≈ 0
    # splitting each link across groups
    @test web_modularity(web, [1, 2, 1, 2]) ≈ 0
    # a single group, and a web without links
    @test web_modularity(web, ones(Int, 4)) ≈ 0 atol = 1.0e-15
    @test web_modularity(falses(3, 3), [1, 2, 3]) == 0
end

@testset "modularity invariances" begin
    rng = Xoshiro(81)
    web = niche_network(rng, 30, 0.15)
    groups = rand(rng, 1:3, 30)
    W = rand(rng, 30, 30) .* web
    for directed in (true, false)
        # direction convention, scale of the weights, and the labels themselves do not matter
        @test web_modularity(web', groups; directed) ≈ web_modularity(web, groups; directed)
        @test web_modularity(W', groups; directed) ≈ web_modularity(W, groups; directed)
        @test web_modularity(7 .* W, groups; directed) ≈ web_modularity(W, groups; directed)
        @test web_modularity(W, [:a, :b, :c][groups]; directed) ≈ web_modularity(W, groups; directed)
        # unit weights on the links give the binary web
        @test web_modularity(Float64.(web), groups; directed) ≈ web_modularity(web, groups; directed)
        # cannibalistic links are left out
        Wc = copy(W)
        Wc[1, 1] = Wc[5, 5] = 3.0
        @test web_modularity(Wc, groups; directed) ≈ web_modularity(W, groups; directed)
        @test abs(web_modularity(W, groups; directed)) <= 1
    end

    @test_throws DimensionMismatch web_modularity(web, groups[1:29])
    @test_throws ArgumentError web_modularity(-W, groups)
    @test_throws ArgumentError web_modularity(web, groups; γ = -1)
end

@testset "modularity against NetworkX and igraph" begin
    # fixed partitions of every bundled web, from test/fixtures/make_modularity.py
    header, rows = FoodWebs.read_csv(joinpath(@__DIR__, "fixtures", "modularity.csv"))
    @test header == ["web", "partition", "directed", "weighted", "gamma", "networkx", "igraph"]
    @test length(rows) == 26 * 16
    webs = Dict{String, Any}()
    for row in rows
        name, partition = row[1], row[2]
        directed, weighted, γ = row[3] == "True", row[4] == "True", parse(Float64, row[5])
        networkx, igraph = parse(Float64, row[6]), parse(Float64, row[7])
        web = get!(() -> foodweb(name), webs, name)
        S = size(web, 1)
        groups = partition == "thirds" ? [3 * (i - 1) ÷ S for i in 1:S] : [(i - 1) % 3 for i in 1:S]
        W = weighted ? [web[i, j] * (1 + (3 * (i - 1) + 7 * (j - 1)) % 5) for i in 1:S, j in 1:S] : web
        Q = web_modularity(W, groups; directed, γ)
        @test Q ≈ networkx atol = 1.0e-12
        @test Q ≈ igraph atol = 1.0e-12
    end
end

# the bipartite modularity of Guimerà, Sales-Pardo & Amaral (2007), from teams of members
function team_modularity(teams, S, groups; γ = 1)
    c = zeros(Int, S, S)
    for team in teams, i in team, j in team
        i != j && (c[i, j] += 1)
    end
    t = [count(team -> i in team, teams) for i in 1:S]
    K = sum(length(team) * (length(team) - 1) for team in teams)
    L = sum(length, teams)
    same = [(i, j) for i in 1:S for j in 1:S if i != j && groups[i] == groups[j]]
    return sum(c[i, j] for (i, j) in same; init = 0) / K - γ * sum(t[i] * t[j] for (i, j) in same; init = 0) / L^2
end

@testset "predator and prey views" begin
    # prey 1 and 2 both eaten by predators 3 and 4: predators 3 and 4 share two prey, so
    # M = (2 + 2)/4 − (2·2 + 2·2)/4² = 1/2 in the predator view, and the same in the prey view
    web = falses(4, 4)
    web[1:2, 3:4] .= true
    @test web_modularity(web, [1, 1, 2, 2]; view = :predator) ≈ 1 / 2
    @test web_modularity(web, [1, 1, 2, 2]; view = :prey) ≈ 1 / 2

    # against the definition from teams, on niche webs and random partitions
    rng = Xoshiro(84)
    for _ in 1:5
        web = niche_network(rng, 25, 0.15)
        groups = rand(rng, 1:4, 25)
        eats(i, j) = i != j && web[i, j] != 0
        prey_of = [[i for i in 1:25 if eats(i, j)] for j in 1:25]
        predators_of = [[j for j in 1:25 if eats(i, j)] for i in 1:25]
        # predator view: each prey's predators are a team; prey view: each predator's prey
        @test web_modularity(web, groups; view = :predator) ≈ team_modularity(filter(!isempty, predators_of), 25, groups)
        @test web_modularity(web, groups; view = :prey) ≈ team_modularity(filter(!isempty, prey_of), 25, groups)
        @test web_modularity(web, groups; view = :prey, γ = 0.5) ≈ team_modularity(filter(!isempty, prey_of), 25, groups; γ = 0.5)
        # the views agree for a symmetric web and differ for this one
        sym = web .| web'
        @test web_modularity(sym, groups; view = :predator) ≈ web_modularity(sym, groups; view = :prey)
        @test !(web_modularity(web, groups; view = :predator) ≈ web_modularity(web, groups; view = :prey))
    end

    # planted guilds: prey 1–10 eaten by predators 21–25 and prey 11–20 by predators 26–30, each
    # link present with probability 0.6; the prey view groups each set of prey, and the predator
    # view each set of predators
    web = falses(30, 30)
    for i in 1:20, j in 21:30
        ((i <= 10) == (j <= 25)) && rand(rng) < 0.6 && (web[i, j] = true)
    end
    # (a species without predators, or without prey, shares them with no one and stays alone)
    eaten = [i for i in 1:30 if any(web[i, :])]
    eating = [j for j in 1:30 if any(web[:, j])]
    prey = compartments(Xoshiro(1), web; view = :prey, runs = 5).groups
    A, B = intersect(eaten, 1:10), intersect(eaten, 11:20)
    @test allequal(prey[A]) && allequal(prey[B]) && prey[A[1]] != prey[B[1]]
    predators = compartments(Xoshiro(1), web; view = :predator, method = :annealing, runs = 3).groups
    A, B = intersect(eating, 21:25), intersect(eating, 26:30)
    @test allequal(predators[A]) && allequal(predators[B]) && predators[A[1]] != predators[B[1]]
    r = modularity_zscore(Xoshiro(2), web; view = :prey, samples = 20, runs = 3)
    @test r.z > 3

    @test_throws ArgumentError web_modularity(rand(Xoshiro(3), 4, 4), [1, 1, 2, 2]; view = :prey)
    @test_throws ArgumentError web_modularity(web, ones(Int, 30); view = :guild)
end

# a random topology with compartments in the strengths only: each pair of 60 species interacts
# with probability 0.25 as predator and prey, strongly (magnitude 1 to 2) within the planted halves
# and weakly (0 to 0.1) between them
function strength_planted(rng)
    truth = repeat(1:2, inner = 30)
    J, web = zeros(60, 60), falses(60, 60)
    for i in 1:60, j in (i + 1):60
        rand(rng) < 0.25 || continue
        m = truth[i] == truth[j] ? 1 + rand(rng) : 0.1 * rand(rng)
        prey, predator = rand(rng, Bool) ? (i, j) : (j, i)
        J[prey, predator], J[predator, prey] = -m, 0.3m
        web[prey, predator] = true
    end
    return J, web, truth
end

@testset "pair weights of community matrices" begin
    # a predator–prey pair (−2, 0.5), a one-way pair (−1, 0), and a competing pair (−1, −4)
    J = [-1.0 -2 -1 -1; 0.5 -1 0 0; 0 0 -1 0; -4 0 0 -1]
    G = pair_weights(J)
    @test G[1, 2] == G[2, 1] == 1 && G[1, 3] == 0 && G[1, 4] == 2 && all(iszero, G[i, i] for i in 1:4)
    T = pair_weights(J; method = :sum)
    @test T[1, 2] == 2.5 && T[1, 3] == 1 && T[1, 4] == 5 && T == T'

    rng = Xoshiro(89)
    web = niche_network(rng, 30, 0.15)
    J = random_predprey(rng, web, Uniform(0, 1), 0.3)
    # the geometric weight does not depend on the abundance units of each species
    D = Diagonal(exp.(randn(rng, 30)))
    @test pair_weights(D * J / D) ≈ pair_weights(J)
    # with equal magnitudes, the summed weights give the undirected modularity of a web without
    # two-way pairs (a pair that eat each other is two links of the binary web but one pair)
    web = cascade_network(rng, 30, 0.15)
    unit = [i == j ? -1.0 : web[i, j] ? -1.0 : web[j, i] ? 1.0 : 0.0 for i in 1:30, j in 1:30]
    groups = compartments(rng, web).groups
    @test web_modularity(pair_weights(unit; method = :sum), groups) ≈ web_modularity(web, groups; directed = false)

    # shuffled weights keep who interacts and the set of weights, and symmetry
    G = pair_weights(J)
    H = shuffle_weights(rng, G)
    @test H == H' && (H .!= 0) == (G .!= 0) && sort(vec(H)) == sort(vec(G))
    flux = rand(rng, 30, 30) .* web
    F = shuffle_weights(rng, flux)
    @test (F .!= 0) == (flux .!= 0) && sort(vec(F)) == sort(vec(flux))

    # compartments in the strengths only: the binary web is no more modular than its rewired
    # versions, while the weights are far more modular than their shuffled versions, and the
    # weighted groups follow the planted halves (a species with only weak links may join the other)
    J, web, truth = strength_planted(Xoshiro(90))
    @test modularity_zscore(Xoshiro(1), web; samples = 30, runs = 3).z < 2
    r = modularity_zscore(Xoshiro(1), pair_weights(J); null = :shuffle, samples = 30, runs = 3)
    @test r.z > 3
    purity = sum(maximum(count(==(h), truth[r.groups .== g]) for h in 1:2) for g in unique(r.groups)) / 60
    @test purity >= 0.85
    # weights drawn from the shuffle null itself score z near 0 on average
    W = pair_weights(J)
    z = [modularity_zscore(rng, shuffle_weights(rng, W); null = :shuffle, samples = 20, runs = 2).z for _ in 1:12]
    @test abs(mean(z)) < 0.7

    @test_throws ArgumentError pair_weights(J; method = :product)
    @test_throws ArgumentError modularity_zscore(pair_weights(J))
end

@testset "signed modularity" begin
    rng = Xoshiro(91)
    # without negative weights, signed modularity is the modularity
    web = niche_network(rng, 30, 0.15)
    groups = compartments(rng, web).groups
    W = rand(rng, 30, 30) .* web
    @test web_modularity(W, groups; signed = true) ≈ web_modularity(W, groups)
    # with both signs, Q = (W⁺Q⁺ − W⁻Q⁻)/(W⁺ + W⁻) for the modularities of the two parts, which the
    # fixtures check against NetworkX and igraph
    M = randn(rng, 30, 30) .* (web .| web')
    P, N = max.(M, 0), max.(-M, 0)
    Wp, Wn = sum(P) - sum(P[i, i] for i in 1:30), sum(N) - sum(N[i, i] for i in 1:30)
    for directed in (true, false)
        expected = (Wp * web_modularity(P, groups; directed) - Wn * web_modularity(N, groups; directed)) / (Wp + Wn)
        @test web_modularity(M, groups; signed = true, directed) ≈ expected
    end

    # signed pair weights: predator–prey pairs negative, competing pairs positive
    J = [-1.0 -2 -1; 0.5 -1 0; -4 0 -1]
    @test pair_weights(J; method = :signed)[1, 2] ≈ -1 && pair_weights(J; method = :signed)[1, 3] ≈ 2

    # planted signed groups: positive weights within three groups of 15, negative between, on a
    # random topology; the signed search recovers them
    truth = repeat(1:3, inner = 15)
    M = zeros(45, 45)
    for i in 1:45, j in (i + 1):45
        rand(rng) < 0.3 || continue
        M[i, j] = M[j, i] = (truth[i] == truth[j] ? 1 : -1) * (0.5 + rand(rng))
    end
    # annealing finds them; Louvain, a faster heuristic, comes within 5%
    r = compartments(Xoshiro(1), M; signed = true, method = :annealing, runs = 3)
    @test r.groups == truth
    @test r.modularity ≈ web_modularity(M, truth; signed = true)
    r = compartments(Xoshiro(1), M; signed = true, runs = 3)
    @test maximum(r.run_modularity) >= 0.95 * web_modularity(M, truth; signed = true)

    @test_throws ArgumentError web_modularity(M, truth)
    @test_throws ArgumentError web_modularity(M .> 0, truth; view = :prey, signed = true)
    @test_throws ArgumentError pair_weights(J; method = :difference)
end

@testset "element types of weight matrices" begin
    # Float32 weights give Float32 weight matrices, and the searches run on them
    web = niche_network(Xoshiro(95), 30, 0.15)
    W = Float32.(Matrix(web))
    J = Float32.(random_predprey(Xoshiro(96), web, Uniform(0, 1), 0.5))
    @test FoodWebs.link_weights(W, false) isa Matrix{Float32}
    @test pair_weights(J) isa Matrix{Float32}
    @test pair_weights(Float64.(J)) ≈ pair_weights(J)
    @test web_modularity(W, [1:15; 1:15]; view = :prey) ≈ web_modularity(web, [1:15; 1:15]; view = :prey)
    for (M, kwargs) in ((W, (;)), (W, (; view = :prey)), (J, (; signed = true)), (pair_weights(J), (;)))
        @test compartments(Xoshiro(97), M; kwargs...).groups == compartments(Xoshiro(97), Float64.(M); kwargs...).groups
    end
    @test source_reliance(W) ≈ source_reliance(Matrix(web))
end
