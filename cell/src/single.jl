# One cell with one temperature: the calorimeter test and the oven test.

const TOLERANCES = (reltol=1e-7, abstol=1e-8)

"State: temperature in K, then what is left of the two reactants."
function single_rate(cell, reactions, state, outside_heat)
    early, main = reaction_rates(reactions, state...)
    warming = early * reactions.rise[1] + main * reactions.rise[2]
    return [warming + outside_heat(state[1]) / (cell.mass * cell.heat_capacity), -early, -main]
end

function solve_single(rate, start, seconds; callback=nothing)
    problem = ODEProblem((state, _, time) -> rate(state, time), start, (0.0, seconds))
    return solve(problem, Rodas5P(); callback, TOLERANCES...)
end

"Seconds until a cell in an oven burns, or `Inf`."
function oven_test(oven_celsius; cell=Cell(), reactions=Reactions(), longest=6 * 3600.0)
    BURNT = 300 + ZERO_CELSIUS
    air = oven_celsius + ZERO_CELSIUS
    # The floor of the cell stands on an insulator.
    area = 2pi * cell.radius * cell.height + pi * cell.radius^2
    heat(temperature) = -area * loss_to_air(cell, temperature, air)
    burnt = ContinuousCallback((state, _, _) -> state[1] - BURNT, terminate!)
    start = [25 + ZERO_CELSIUS, 1.0, 1.0]
    solution = solve_single(
        (state, _) -> single_rate(cell, reactions, state, heat), start, longest; callback=burnt
    )
    return solution.t[end] < longest ? solution.t[end] : Inf
end

Base.@kwdef struct Calorimeter
    start::Float64 = 50.0                 # C
    step::Float64 = 5.0                   # K
    heating::Float64 = 5 / 60             # K/s
    wait::Float64 = 30 * 60.0             # s
    seek::Float64 = 10 * 60.0             # s
    threshold::Float64 = 0.02 / 60        # K/s that count as self-heating
end

"""
Heat, wait and seek, the way a calorimeter finds where a cell begins to heat itself. Returns that
temperature and the peak, in C.
"""
function calorimeter_test(; cell=Cell(), reactions=Reactions(), calorimeter=Calorimeter())
    (; start, step, heating, wait, seek, threshold) = calorimeter
    none(_) = 0.0
    alone(state, _) = single_rate(cell, reactions, state, none)
    state = [start + ZERO_CELSIUS, 1.0, 1.0]
    while state[1] < 250 + ZERO_CELSIUS
        warmed = solve_single((s, _) -> alone(s, 0.0) .+ [heating, 0, 0], state, step / heating)
        rested = solve_single(alone, warmed.u[end], wait)
        watched = solve_single(alone, rested.u[end], seek)
        state = watched.u[end]
        if (state[1] - rested.u[end][1]) / seek > threshold
            last = solve_single(alone, state, 48 * 3600.0)
            peak = maximum(first, last.u)
            return (; onset=rested.u[end][1] - ZERO_CELSIUS, peak=peak - ZERO_CELSIUS)
        end
    end
    error("the cell never heated itself")
end
