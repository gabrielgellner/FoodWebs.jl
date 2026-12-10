using FoodWebs
using Test
using Random: Xoshiro
using Statistics: mean, std
using Distributions: Uniform

# three planted compartments of 20 species, linked inside with probability 0.3 and between with
# probability 0.01
function planted_web(rng)
    truth = repeat(1:3, inner = 20)
    web = [i != j && rand(rng) < (truth[i] == truth[j] ? 0.3 : 0.01) for i in 1:60, j in 1:60]
    return web, truth
end

@testset "partition search recovers planted compartments" begin
    web, truth = planted_web(Xoshiro(82))
    for method in (:louvain, :annealing), directed in (true, false)
        r = compartments(Xoshiro(1), web; method, directed, runs = 5)
        @test r.groups == truth
        @test r.modularity ≈ web_modularity(web, truth; directed)
        @test all(≈(r.modularity), r.run_modularity)
        @test all(x -> x == 0 || x == 1, r.coassignment)
    end
end

@testset "partition search properties" begin
    fw = foodweb("cheddar/tl84")
    S = size(fw, 1)
    linked(i, j) = fw[i, j] != 0 || fw[j, i] != 0
    for method in (:louvain, :annealing)
        r = compartments(Xoshiro(2), fw; method, runs = 4)
        @test r.modularity ≈ web_modularity(fw, r.groups)
        @test length(r.run_modularity) == 4 && all(q -> 0 < q <= 1, r.run_modularity)
        # labels 1, 2, … in order of first appearance
        @test r.groups[1] == 1 && all(maximum(r.groups[1:(i - 1)]) + 1 >= r.groups[i] for i in 2:S)
        # every group is connected
        for c in unique(r.groups)
            members = findall(==(c), r.groups)
            reached = Set([first(members)])
            frontier = [first(members)]
            while !isempty(frontier)
                v = pop!(frontier)
                for u in members
                    (u ∉ reached && linked(u, v)) && (push!(reached, u); push!(frontier, u))
                end
            end
            @test length(reached) == length(members)
        end
        D = r.coassignment
        @test D == D' && all(==(1), D[i, i] for i in 1:S) && all(x -> 0 <= x <= 1, D)
        # reproducible from a seeded rng
        @test compartments(Xoshiro(2), fw; method, runs = 4) == r
    end
    # a higher resolution gives at least as many groups
    @test maximum(compartments(Xoshiro(3), fw; γ = 2).groups) >= maximum(compartments(Xoshiro(3), fw; γ = 0.5).groups)
    # a web without links: every species alone
    r = compartments(Xoshiro(4), falses(4, 4))
    @test r.groups == 1:4 && r.modularity == 0

    @test_throws ArgumentError compartments(fw; method = :spectral)
    @test_throws ArgumentError compartments(fw; runs = 0)
    @test_throws ArgumentError compartments(fw; threshold = 0)
    @test_throws ArgumentError compartments(fw; γ = -1)
    @test_throws ArgumentError compartments(-ones(3, 3))
end

@testset "modularity moves and merges" begin
    # the gains of moves and merges match the change in Q, and the group lists stay consistent,
    # for the density view and for signed weights
    rng = Xoshiro(11)
    web = niche_network(rng, 30, 0.15)
    J = random_predprey(rng, web, Uniform(0, 1), 0.5)
    for obj in (
            FoodWebs.modularity_objective(web, :density, true, 1),
            FoodWebs.modularity_objective(J, :density, false, 1; signed = true),
        )
        S = size(obj.w, 1)
        st = FoodWebs.ModularityState(Matrix{Float64}(obj.w), obj.terms, rand(rng, 1:6, S); obj.total)
        Q(g) = FoodWebs.partition_modularity(obj, g)
        for _ in 1:200
            if rand(rng) < 0.8
                v, b = rand(rng, 1:S), rand(rng, 1:S)
                g = copy(st.groups)
                g[v] = b
                @test FoodWebs.move_gain(st, v, b) ≈ Q(g) - Q(st.groups) atol = 1.0e-12
                FoodWebs.move!(st, v, b)
            elseif length(st.occupied) >= 2
                a, b = rand(rng, st.occupied, 2)
                a == b && continue
                g = replace(st.groups, b => a)
                @test FoodWebs.merge_gain(st, a, b) ≈ Q(g) - Q(st.groups) atol = 1.0e-12
                FoodWebs.merge!(st, a, b)
                @test st.groups == g
            end
        end
        @test st.occupied == sort(unique(st.groups))
        @test all(sort(st.members[c]) == findall(==(c), st.groups) for c in 1:S)
        @test all(st.members[st.groups[v]][st.position[v]] == v for v in 1:S)
        @test all(sum(st.so[st.groups .== c, :]; dims = 1) ≈ st.Gout[c:c, :] for c in st.occupied)
    end
end

@testset "partition search against exact optima" begin
    # maximum modularity of the sparsest small webs, from test/fixtures/make_modularity_optimum.py
    header, rows = FoodWebs.read_csv(joinpath(@__DIR__, "fixtures", "modularity_optimum.csv"))
    @test header == ["web", "directed", "optimum"]
    @test length(rows) == 10
    for (k, row) in enumerate(rows)
        fw, directed, optimum = foodweb(row[1]), row[2] == "True", parse(Float64, row[3])
        found = map((:louvain, :annealing)) do method
            r = compartments(Xoshiro(k), fw; directed, method, runs = 10)
            maximum(r.run_modularity)
        end
        @test all(<=(optimum + 1.0e-9), found)
        @test all(>=(optimum - 0.01), found)
        @test maximum(found) >= optimum - 0.001
    end
end

@testset "modularity z-scores" begin
    # webs drawn from the null model itself score z near 0 on average, for both kinds of null (the
    # mean of 15 z-scores has a standard error of about 0.27; the bound is about 3 of them)
    rng = Xoshiro(83)
    base = niche_network(rng, 30, 0.12)
    rewired_z = [modularity_zscore(rng, rewire_links(rng, base); samples = 30, runs = 3).z for _ in 1:15]
    @test abs(mean(rewired_z)) < 0.8
    niche_z = [modularity_zscore(rng, niche_network(rng, 30, 0.12); null = niche_network, samples = 30, runs = 3).z for _ in 1:15]
    @test abs(mean(niche_z)) < 0.8

    # planted compartments stand far above their rewired versions
    web, truth = planted_web(Xoshiro(84))
    r = modularity_zscore(Xoshiro(1), web; samples = 30, runs = 3)
    @test r.z > 5 && r.p == 0
    @test r.groups == truth
    @test r.observed ≈ web_modularity(web, truth)
    @test length(r.null_modularity) == 30
    @test r.mean ≈ mean(r.null_modularity) && r.sd ≈ std(r.null_modularity)
    # Tuesday Lake is more modular than its rewired versions (Guimerà et al. 2010)
    @test modularity_zscore(Xoshiro(2), foodweb("cheddar/tl84"); samples = 30, runs = 3).z > 3
    # reproducible from a seeded rng
    @test modularity_zscore(Xoshiro(3), base; samples = 10, runs = 2) == modularity_zscore(Xoshiro(3), base; samples = 10, runs = 2)

    @test_throws ArgumentError modularity_zscore(rand(Xoshiro(4), 5, 5))
    @test_throws ArgumentError modularity_zscore(base; null = :swap)
    @test_throws ArgumentError modularity_zscore(base; samples = 1)
end
