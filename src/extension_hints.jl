# # Hints for the extension functions
# The functions below get their methods from package extensions. Calling one before its weak
# dependency is loaded throws a `MethodError`; the hint names the package to load.

# Each extension, how to load it, and the functions it enables
const EXTENSIONS = (
    (
        name = :FoodWebsPolytopeSamplersExt, load = "`using PolytopeSamplers`",
        functions = (sample_communities, mean_coordinates, feasible_growth_rates),
    ),
    (
        name = :FoodWebsSciMLBaseExt, load = "`using SciMLBase` and a solver package such as OrdinaryDiffEqTsit5",
        functions = (
            lotka_volterra, lotka_volterra_problem, lotka_volterra_dynamics, pulse_response, type2_problem, type2_dynamics,
            response_problem, response_dynamics,
        ),
    ),
    (
        name = :FoodWebsMakieExt, load = "a Makie backend, such as `using CairoMakie`",
        functions = (
            foodwebplot, foodwebplot!, massplot, massplot!, blockplot, blockplot!, eigenplot, eigenplot!,
            loopplot, loopplot!,
        ),
    ),
)

function extension_hint(io::IO, exc::MethodError, argtypes, kwargs)
    for ext in EXTENSIONS
        any(f -> exc.f === f, ext.functions) || continue
        Base.get_extension(@__MODULE__, ext.name) === nothing || return nothing
        print(io, "\n", nameof(exc.f), " needs a package extension; enable it with ", ext.load, ".")
        return nothing
    end
    return nothing
end

function __init__()
    Base.Experimental.register_error_hint(extension_hint, MethodError)
    return nothing
end
