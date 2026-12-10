# # Flow networks
# Ecological network analysis of a web of flows at steady state: each compartment's inputs and
# inflows equal its outflows, exports and respiration. The indices follow enaR (Borrett & Lau
# 2014), with trophic levels and the omnivory index as in NetIndices (Kones et al. 2009). Flows
# run from row to column, so the fluxes of `fluxes_from_metabolism` over `[prey, predator]` are
# flows.

"""
    FlowNetwork(flows; inputs, exports = 0, respiration = 0, living = true, names, tol = 0.05)

A network of compartments and the flows between them at steady state: `flows[i, j]` is the flow
from compartment `i` to compartment `j`, and each compartment has an input from outside, an export
and a respiration, numbers or one per compartment. `living` marks the compartments that are
organisms; the others, such as detritus, have trophic level 1 and do not prey on what flows into
them. Throws an `ArgumentError` when some compartment's inputs and inflows differ from its
outflows, exports and respiration by more than `tol` of its outflows, the check of enaR's
`ssCheck`; pass `tol = Inf` to skip it. The positional constructor
`FlowNetwork(flows, inputs, exports, respiration, living, names)`, with one value per
compartment, checks the lengths and signs but not the steady state.

The indices are [`throughflow`](@ref), [`total_system_throughflow`](@ref),
[`total_system_throughput`](@ref), [`average_path_length`](@ref),
[`finn_cycling_index`](@ref), [`ascendency`](@ref), [`mixed_trophic_impact`](@ref), and the
flow-weighted [`trophic_levels`](@ref) and [`omnivory_index`](@ref).
"""
struct FlowNetwork
    flows::Matrix{Float64}
    inputs::Vector{Float64}
    exports::Vector{Float64}
    respiration::Vector{Float64}
    living::Vector{Bool}
    names::Vector{String}
    function FlowNetwork(
            flows::AbstractMatrix{<:Real}, inputs::AbstractVector{<:Real}, exports::AbstractVector{<:Real},
            respiration::AbstractVector{<:Real}, living::AbstractVector{Bool}, names::AbstractVector
        )
        n = LinearAlgebra.checksquare(flows)
        for (v, name) in ((inputs, "inputs"), (exports, "exports"), (respiration, "respiration"), (living, "living"), (names, "names"))
            length(v) == n || throw(DimensionMismatch("$name must have length $n"))
        end
        all(>=(0), flows) && all(>=(0), inputs) && all(>=(0), exports) && all(>=(0), respiration) ||
            throw(ArgumentError("flows, inputs, exports and respiration must be non-negative"))
        return new(
            Matrix{Float64}(flows), Vector{Float64}(inputs), Vector{Float64}(exports),
            Vector{Float64}(respiration), Vector{Bool}(living), string.(names),
        )
    end
end

function FlowNetwork(
        flows::AbstractMatrix{<:Real}; inputs, exports = 0.0, respiration = 0.0, living = true,
        names = string.(axes(flows, 1)), tol::Real = 0.05
    )
    n = LinearAlgebra.checksquare(flows)
    alive = living isa Bool ? fill(living, n) : living
    net = FlowNetwork(
        flows, compartment_values(inputs, n, "inputs"), compartment_values(exports, n, "exports"),
        compartment_values(respiration, n, "respiration"), alive, names
    )
    inflow = throughflow(net)
    outflow = vec(sum(net.flows; dims = 2)) .+ net.exports .+ net.respiration
    unbalanced = [i for i in 1:n if abs(inflow[i] - outflow[i]) > tol * outflow[i]]
    isempty(unbalanced) || throw(
        ArgumentError("compartments $unbalanced are not at steady state: their inflows and outflows differ by more than $tol")
    )
    return net
end

"""
    FlowNetwork(from, to, values; components, externals = nothing, respiration_externals = (),
                living = true, tol = 0.05)

The network of the flows `values[k]` from compartment `from[k]` to compartment `to[k]`, as
linear inverse models (LIM) and edge lists give them. `components` names the compartments
in order; every other name is outside the network:

- A flow between two components is a flow of the matrix; flows between the same pair add up.
- A flow into a component from outside is an input.
- A flow from a component to outside is respiration when its destination is in
  `respiration_externals`, and an export otherwise.

With `externals` given, every name must be a component or an external, which catches a
misspelled compartment. `living` and `tol` are those of the matrix constructor. Throws an
`ArgumentError` for a flow between two names outside the network and for a negative value.

```julia
m = PolytopeSamplers.LIM.read("model.txt")
net = FlowNetwork(m.from, m.to, x; components = m.components, externals = m.externals,
                  respiration_externals = ["CO2"])
```
"""
function FlowNetwork(
        from::AbstractVector, to::AbstractVector, values::AbstractVector{<:Real};
        components, externals = nothing, respiration_externals = (), living = true,
        tol::Real = 0.05,
    )
    length(from) == length(to) == length(values) ||
        throw(DimensionMismatch("from, to and values must have the same length"))
    names = string.(collect(components))
    allunique(names) || throw(ArgumentError("components must have distinct names"))
    index = Dict(c => i for (i, c) in enumerate(names))
    outside = externals === nothing ? nothing : Set(string.(externals))
    respired = Set(string.(respiration_externals))
    n = length(names)
    T, z, e, r = zeros(n, n), zeros(n), zeros(n), zeros(n)
    for (a, b, v) in zip(string.(from), string.(to), values)
        if outside !== nothing
            for c in (a, b)
                haskey(index, c) || c in outside ||
                    throw(ArgumentError("$c is neither a component nor an external"))
            end
        end
        v >= 0 || throw(ArgumentError("the flow from $a to $b is negative: $v"))
        i, j = get(index, a, 0), get(index, b, 0)
        if i > 0 && j > 0
            T[i, j] += v
        elseif j > 0
            z[j] += v
        elseif i > 0
            (b in respired ? r : e)[i] += v
        else
            throw(ArgumentError("the flow from $a to $b joins no component"))
        end
    end
    return FlowNetwork(T; inputs = z, exports = e, respiration = r, living, names, tol)
end

Base.show(io::IO, net::FlowNetwork) = print(
    io, "FlowNetwork with ", length(net.inputs), " compartments and ", count(>(0), net.flows), " flows"
)

"""
    throughflow(net::FlowNetwork)

The throughflow of each compartment, its input plus its inflows from other compartments; at
steady state this equals its outflows, export and respiration.
"""
throughflow(net::FlowNetwork) = net.inputs .+ vec(sum(net.flows; dims = 1))

"""
    total_system_throughflow(net::FlowNetwork)

The sum of the compartments' [`throughflow`](@ref), `TST`.
"""
total_system_throughflow(net::FlowNetwork) = sum(throughflow(net))

"""
    total_system_throughput(net::FlowNetwork)

The sum of every flow, inputs, exports and respiration included, `TST_p` (Ulanowicz 1986), the
total of the flow matrix that [`ascendency`](@ref) extends with the boundary.
"""
total_system_throughput(net::FlowNetwork) = sum(net.flows) + sum(net.inputs) + sum(net.exports) + sum(net.respiration)

"""
    average_path_length(net::FlowNetwork)

The mean number of compartments a unit of input passes through before it leaves,
`TST / Σ inputs` (Finn 1976).
"""
average_path_length(net::FlowNetwork) = total_system_throughflow(net) / sum(net.inputs)

# The integral flow matrix N = (I - G)⁻¹, with G[i, j] the fraction of j's throughflow that flows to
# i; n[i, i] is the expected number of visits of a unit flowing through i
function integral_flow(net::FlowNetwork)
    T = throughflow(net)
    G = [T[j] > 0 ? net.flows[j, i] / T[j] : 0.0 for i in eachindex(T), j in eachindex(T)]
    return network_inverse(I - G)
end

# The inverse of the matrix of a flow network's path sums, which is singular when some flow
# cycles without loss
function network_inverse(M)
    try
        return inv(M)
    catch err
        err isa LinearAlgebra.SingularException || rethrow()
        throw(ArgumentError("the network has a cycle with no losses, so its path sums diverge"))
    end
end

"""
    finn_cycling_index(net::FlowNetwork)

The fraction of the [`total_system_throughflow`](@ref) that cycles, `TST_c / TST` (Finn 1980),
following enaR's `enaFlow`: compartment `i` returns a fraction `1 - 1/n_ii` of its throughflow to
itself, where `n_ii` is the diagonal of the integral flow matrix `(I - G)⁻¹` and `G[i, j]` is the
fraction of `j`'s throughflow that flows to `i`, so `TST_c = Σ_i (1 - 1/n_ii) T_i`. NetIndices'
`FCIb` divides `TST_c` by the [`total_system_throughput`](@ref) instead, which gives a smaller
value. Throws an `ArgumentError` when flow cycles with no losses.

Finn, J. T. Measures of ecosystem structure and function derived from analysis of flows. J. Theor.
Biol. 56, 363–380 (1976).

Finn, J. T. Flow analysis of models of the Hubbard Brook ecosystem. Ecology 61, 562–571 (1980).
"""
function finn_cycling_index(net::FlowNetwork)
    T = throughflow(net)
    n = LinearAlgebra.diag(integral_flow(net))
    return sum((1 .- 1 ./ n) .* T) / sum(T)
end

"""
    ascendency(net::FlowNetwork)

Ulanowicz's information measures of the flows, in bits (base-2 logarithms, as in enaR), as a named
tuple:

- `capacity`: the development capacity `C = -Σ T_ij log2(T_ij / T..)`;
- `ascendency`: `A = Σ T_ij log2(T_ij T.. / (T_i. T_.j))`, the part of `C` from the organization
  of the flows;
- `overhead`: `C - A`;
- `diversity`: the flow diversity `C / T..`;
- `mutual_information`: the average mutual information `A / T..`.

The sums run over the flow matrix extended with an input row and export and respiration columns,
`T..` is its total, the [`total_system_throughput`](@ref), and `T_i.` and `T_.j` are its row and
column sums.

Ulanowicz, R. E. Growth and Development: Ecosystems Phenomenology (Springer, 1986).
"""
function ascendency(net::FlowNetwork)
    n = length(net.inputs)
    # compartments, then export and respiration columns and an input row
    T = zeros(n + 3, n + 3)
    T[1:n, 1:n] = net.flows
    T[1:n, n + 1] = net.exports
    T[1:n, n + 2] = net.respiration
    T[n + 3, 1:n] = net.inputs
    total = sum(T)
    row, col = vec(sum(T; dims = 2)), vec(sum(T; dims = 1))
    capacity = -sum(T[i, j] * log2(T[i, j] / total) for i in 1:(n + 3), j in 1:(n + 3) if T[i, j] > 0)
    A = sum(T[i, j] * log2(T[i, j] * total / (row[i] * col[j])) for i in 1:(n + 3), j in 1:(n + 3) if T[i, j] > 0)
    return (;
        ascendency = A, capacity, overhead = capacity - A, diversity = capacity / total,
        mutual_information = A / total,
    )
end

# The diet matrix p[i, j], the share of compartment i's inflow from other compartments that comes
# from j, without cannibalism; zero for non-living compartments
function flow_diets(net::FlowNetwork)
    n = length(net.inputs)
    inflow = [sum(net.flows[j, i] for j in 1:n if j != i; init = 0.0) for i in 1:n]
    return [net.living[i] && inflow[i] > 0 && j != i ? net.flows[j, i] / inflow[i] : 0.0 for i in 1:n, j in 1:n]
end

"""
    trophic_levels(net::FlowNetwork)

The flow-weighted trophic level of each compartment: 1 for non-living compartments and those
with no inflow from other compartments, and otherwise 1 plus the mean level of the compartments it
takes inflow from, weighted by those inflows (NetIndices' `TrophInd`). Cannibalistic flows are
left out, as in [`trophic_levels`](@ref) of a web. NetIndices keeps a cannibal's flow to itself in
its diet but not in its level, which lowers the level by the share of that flow: for the blue crab
of Chesapeake Bay, 3.41 against 3.50 here.
"""
function trophic_levels(net::FlowNetwork)
    p = flow_diets(net)
    return (I - p) \ ones(size(p, 1))
end

"""
    omnivory_index(net::FlowNetwork)

The omnivory index of each compartment, the variance of the trophic levels of its prey weighted by
its diet, `Σ_j p_ij (TL_j - (TL_i - 1))²` (Pauly et al. 1993, NetIndices' `TrophInd`): 0 for a
compartment that feeds on one trophic level. The diets and levels are those of
[`trophic_levels`](@ref), without cannibalism.

Pauly, D., Soriano-Bartz, M. L. & Palomares, M. L. D. Improved construction, parametrization and
interpretation of steady-state ecosystem models. In Trophic Models of Aquatic Ecosystems, 1–13
(ICLARM, 1993).
"""
function omnivory_index(net::FlowNetwork)
    p = flow_diets(net)
    TL = trophic_levels(net)
    return [sum(p[i, j] * (TL[j] - (TL[i] - 1))^2 for j in eachindex(TL)) for i in eachindex(TL)]
end

"""
    mixed_trophic_impact(net::FlowNetwork)

The mixed trophic impact `M[i, j]` of compartment `i` on compartment `j`, direct and through every
path (Ulanowicz & Puccia 1990), following enaR's `enaMTI`: `M = (I - Q)⁻¹ - I` with the direct
impacts `Q[i, j] = d[i, j] - f[j, i]`. The diet share `d[i, j]` is the flow from `i` to `j` over
`j`'s [`throughflow`](@ref), the benefit of prey `i` to `j`; the host share `f[j, i]` is the flow
from `j` to `i` over `j`'s throughflow less its respiration, the cost to prey `j` of `i`, and is zero
when `i` is not living. Throws an `ArgumentError` when the impacts around a cycle do not decay.

Ulanowicz, R. E. & Puccia, C. J. Mixed trophic impacts in ecosystems. Coenoses 5, 7–16 (1990).
"""
function mixed_trophic_impact(net::FlowNetwork)
    T = throughflow(net)
    n = length(T)
    d = [T[j] > 0 ? net.flows[i, j] / T[j] : 0.0 for i in 1:n, j in 1:n]
    f = [net.living[j] && T[i] > net.respiration[i] ? net.flows[i, j] / (T[i] - net.respiration[i]) : 0.0 for i in 1:n, j in 1:n]
    Q = d - f'
    return network_inverse(I - Q) - I
end

# A number for every compartment, or one per compartment
function compartment_values(v, n::Integer, name)
    v isa Real && return fill(float(v), n)
    length(v) == n || throw(DimensionMismatch("$name must have length $n"))
    return float.(collect(v))
end

"""
    energy_budget(net::FlowNetwork; efficiency)

The energy budget of each compartment of `net`, from its flows and the assimilation efficiency
of each compartment (a number, or one per compartment; ignored for non-living compartments). It
returns a named tuple of vectors:

- `consumption`: the input and inflows from other compartments (the [`throughflow`](@ref)); for
  a primary producer, its input is its production;
- `egestion`: the unassimilated part, `(1 - efficiency) * consumption`;
- `assimilation`: `efficiency * consumption`;
- `respiration` and `exports`: those of `net`;
- `production`: assimilation less respiration;
- `predation`: the flows to living compartments, what the compartment loses to its consumers;
- `mortality`: the non-predatory mortality, production less predation and exports;
- `production_efficiency`: production over assimilation, `P/A`.

For a living compartment at steady state, consumption is egestion, respiration, predation,
exports and mortality, and its flows to non-living compartments are its egestion and mortality.
A negative mortality means the compartment loses more to predation than it produces. Egestion,
assimilation, production, mortality and production efficiency are `NaN` for non-living
compartments.

These are the variables a linear inverse model defines for each group as `Consumption`, `Unass`,
`Prod` and `Consumed`, and the mortality and `P/A` that [`community_matrix`](@ref
community_matrix(::FlowNetwork, ::AbstractVector{<:Real})) takes by default.
"""
function energy_budget(net::FlowNetwork; efficiency)
    n = length(net.inputs)
    a = compartment_values(efficiency, n, "efficiency")
    all(i -> !net.living[i] || 0 < a[i] <= 1, 1:n) ||
        throw(ArgumentError("efficiency must be in (0, 1] for living compartments"))
    living(v) = [net.living[i] ? v[i] : NaN for i in 1:n]
    consumption = throughflow(net)
    predation = [sum(net.flows[i, j] for j in 1:n if net.living[j]; init = 0.0) for i in 1:n]
    assimilation = living(a .* consumption)
    production = assimilation .- net.respiration
    return (;
        consumption,
        egestion = living((1 .- a) .* consumption),
        assimilation,
        respiration = copy(net.respiration),
        exports = copy(net.exports),
        production,
        predation,
        mortality = production .- predation .- net.exports,
        production_efficiency = production ./ assimilation,
    )
end

"""
    community_matrix(net::FlowNetwork, x; efficiency, production_efficiency, mortality,
                     net_flows = true)

The community matrix (Jacobian) of the Lotka–Volterra model with linear feeding whose
equilibrium has the flows of `net` and the biomasses `x` (de Ruiter, Neutel & Moore 1995; Neutel
& Thorne 2014), as the R package fwstability builds it. Feeding follows `F[i, j] = c_ij x_i x_j`,
so for a flow `F[i, j]` from living prey `i` to living predator `j`:

- `J[i, j] = -F[i, j] / x[j]`, the effect of the predator on its prey;
- `J[j, i] = a[j] p[j] F[i, j] / x[i]`, the effect of the prey on its predator, with `a` the
  assimilation efficiency and `p` the production efficiency of the predator.

A non-living compartment `d`, such as detritus, is eaten by mass action and fed by its donors:

- `J[c, d] = a[c] p[c] F[d, c] / x[d]`, the effect of `d` on a living consumer `c`;
- `J[d, c] = (F[c, d] - F[d, c] + Σ_k (1 - a[k]) F[c, k] s[k, d]) / x[c]` for any other
  compartment `c`: what `c` sends to `d`, less what it takes from `d` when `c` is living, plus the
  egestion of each living consumer `k` of `c` from eating it. `s[k, d]` is the share of `k`'s flows
  to non-living compartments that goes to `d`.

The diagonal holds the self-damping. A living compartment has `-mortality`, its non-predatory
mortality rate; this assumes all non-predatory mortality is density dependent, the most
self-limitation it can have. A non-living compartment has minus its flows to living compartments,
each times the consumer's assimilation efficiency, and to non-living compartments, over its
biomass.

`efficiency` is the assimilation efficiency of each compartment (a number or one per
compartment). `production_efficiency` and `mortality` (a rate per unit biomass) default to the
`production_efficiency` and `mortality ./ x` of [`energy_budget`](@ref). With `net_flows`,
two living compartments that eat each other interact through the net flow between them. External
flows only enter through the budget.

[`normalize_diagonal`](@ref) turns `J` into the matrix of Neutel & Thorne (2014), whose
[`spectral_abscissa`](@ref) is the fraction of the maximum self-damping the web needs to be
stable.

de Ruiter, P. C., Neutel, A.-M. & Moore, J. C. Energetics, patterns of interaction strengths, and
stability in real ecosystems. Science 269, 1257–1260 (1995).

Neutel, A.-M. & Thorne, M. A. S. Interaction strengths in balanced carbon cycles and the absence of
a relation between ecosystem complexity and stability. Ecol. Lett. 17, 651–661 (2014).
"""
function community_matrix(
        net::FlowNetwork, x::AbstractVector{<:Real}; efficiency, production_efficiency = nothing,
        mortality = nothing, net_flows::Bool = true,
    )
    n = length(net.inputs)
    length(x) == n || throw(DimensionMismatch("x must have length $n"))
    all(>(0), x) || throw(ArgumentError("biomasses must be positive"))
    x = float.(x)
    budget = energy_budget(net; efficiency)
    a = compartment_values(efficiency, n, "efficiency")
    p = production_efficiency === nothing ? budget.production_efficiency :
        compartment_values(production_efficiency, n, "production_efficiency")
    m = mortality === nothing ? budget.mortality ./ x : compartment_values(mortality, n, "mortality")
    F, L = net.flows, net.living
    J = zeros(n, n)
    for i in 1:n, j in 1:n
        (i == j || !L[j]) && continue
        if L[i]
            f = net_flows ? max(F[i, j] - F[j, i], 0.0) : F[i, j]
            f > 0 || continue
            J[i, j] -= f / x[j]
            J[j, i] += a[j] * p[j] * f / x[i]
        elseif F[i, j] > 0
            J[j, i] += a[j] * p[j] * F[i, j] / x[i]
        end
    end
    to_dead = [sum(F[k, d] for d in 1:n if !L[d]; init = 0.0) for k in 1:n]
    for d in 1:n, c in 1:n
        (L[d] || c == d) && continue
        egestion = sum(
            (1 - a[k]) * F[c, k] * F[k, d] / to_dead[k] for k in 1:n if L[k] && F[c, k] > 0 && to_dead[k] > 0;
            init = 0.0
        )
        J[d, c] = (F[c, d] - (L[c] ? F[d, c] : 0.0) + egestion) / x[c]
    end
    for i in 1:n
        J[i, i] = L[i] ? -m[i] :
            -(sum(a[k] * F[i, k] for k in 1:n if L[k]; init = 0.0) + sum(F[i, k] for k in 1:n if !L[k]; init = 0.0)) / x[i]
    end
    return J
end

"""
    normalize_diagonal(J, living)

The community matrix `J` with each row divided by the magnitude of its diagonal entry, and the
diagonal set to 0 for the `living` compartments (a `Bool` per row) and -1 for the others (Neutel &
Thorne 2014). Neutel & Thorne read its [`spectral_abscissa`](@ref), `λd`, as the fraction of the
self-damping on the diagonal of `J` that the living compartments need for the web to be stable:
smaller values mean more stable webs, and `λd > 1` means the web needs more self-damping than
its non-predatory mortality gives. The matrix is dimensionless, so `λd` does not depend on the
time unit of the flows. Throws an
`ArgumentError` when a diagonal entry is not negative, as for a compartment whose non-predatory
mortality in [`energy_budget`](@ref) is not positive.

```julia
J = community_matrix(net, x; efficiency)
λd = spectral_abscissa(normalize_diagonal(J, net.living))
```
"""
function normalize_diagonal(J::AbstractMatrix{<:Real}, living::AbstractVector{Bool})
    n = LinearAlgebra.checksquare(J)
    length(living) == n || throw(DimensionMismatch("living must have length $n"))
    d = diag(J)
    all(<(0), d) || throw(ArgumentError("rows $(findall(>=(0), d)) have a diagonal that is not negative"))
    N = J ./ abs.(d)
    for i in 1:n
        N[i, i] = living[i] ? 0.0 : -1.0
    end
    return N
end
