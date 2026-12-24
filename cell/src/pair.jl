# Two cells side by side in open air. Each is divided into rings and sectors. The first one is
# heated until it burns, and throws gas, flame and hot pieces at the second one.

const RINGS, SECTORS = 4, 8
const NODES = RINGS * SECTORS
const BURNT = 0.3 # share of the main reaction that counts as burnt

"What a burning cell does to the cell beside it."
Base.@kwdef struct Outburst
    lost_mass::Float64 = 0.61 # share of the cell that is thrown out (Sharp and others, 2022)
    vented::Float64 = 1.0     # heat of the burning gas, for every joule that the reactions release
    catch_::Float64 = 1.57    # share of what points at the next cell that heats it, at no distance
    reach::Float64 = 0.00412  # m over which that share falls to a third
    seconds::Float64 = 138.0  # for two thirds of it to arrive
end

struct PairTest
    charge::Float64
    spacing::Float64 # m
    seconds::Float64 # between the two fires, Inf if the second cell did not burn
    peak::Float64    # C, of the second cell
end

"Published by Chen Long and others (2023)."
const PAIR_TESTS = [
    PairTest(1.0, 0.002, 109, 546.6), PairTest(1.0, 0.004, Inf, 140.1),
    PairTest(1.0, 0.006, Inf, 56.3), PairTest(0.8, 0.002, 145, 587.6),
    PairTest(0.5, 0.002, Inf, 105.5), PairTest(0.3, 0.002, Inf, 70.7),
]

"The parts of a pair that do not change, worked out once."
struct Pair
    cell::Cell
    reactions::Reactions
    outburst::Outburst
    charge::Float64
    share::Vector{Float64}     # of the cell's mass in every ring
    outward::Vector{Float64}   # W/K from each ring to the next
    around::Vector{Float64}    # W/K from each sector to the next
    across::Vector{Float64}    # width over length of the air between the cells, for every sector
    facing::Vector{Float64}    # m of every sector that look straight at the other cell
    aim::Vector{Float64}       # share of the flame that each sector meets
    caught::Float64            # share of everything thrown out that heats the other cell
end

function Pair(charge, spacing; cell=Cell(), reactions=Reactions(), outburst=Outburst())
    angle, width = 2pi / SECTORS, cell.radius / RINGS
    inner = (0:(RINGS - 1)) .* width
    share = [(2k - 1) / RINGS^2 / SECTORS for k in 1:RINGS]
    outward = [
        cell.across_layers * angle * cell.height / log((inner[k] + 1.5width) / (inner[k] + 0.5width)) for
        k in 1:(RINGS - 1)
    ]
    can(k) = k == RINGS ? cell.can_conductance : 0.0
    around = [
        (cell.along_layers * width + can(k)) * cell.height / ((inner[k] + 0.5width) * angle) for
        k in 1:RINGS
    ]
    across, facing = zeros(SECTORS), zeros(SECTORS)
    SLICES = 24
    for sector in 1:SECTORS, slice in 1:SLICES
        toward = cos((sector - 1.5 + (slice - 0.5) / SLICES) * angle)
        toward > 0 || continue
        strip = cell.radius * angle / SLICES * toward
        across[sector] += strip / (spacing + 2cell.radius * (1 - toward))
        toward > sqrt(0.5) && (facing[sector] += strip)
    end
    across .*= 1 + spacing / (2cell.radius + spacing) / sum(across)
    aim = [max(0.0, cos((sector - 1) * angle)) for sector in 1:SECTORS]
    slice = asin(cell.radius / (2cell.radius + spacing)) / pi
    caught = outburst.catch_ * exp(-(spacing / outburst.reach)^2) * slice
    return Pair(
        cell, reactions, outburst, charge, share, outward, around, across, facing,
        aim ./ sum(aim), caught,
    )
end

opposite(sector) = mod1(SECTORS ÷ 2 + 2 - sector, SECTORS)
open_side(sector) = facing_quarter(sector) != 0
facing_quarter(sector) = round(Int, 4 * (sector - 1) / SECTORS, RoundNearestTiesAway) % 4

"Everything that changes, as views into one long vector."
struct Views{A,B}
    temperature::A # K, by ring, sector and cell
    early::A       # what is left of both reactants
    main::A
    outside::B     # J that have left each cell and not arrived anywhere yet
end

function Views(u)
    grid(k) = reshape(view(u, (2k * NODES + 1):(2(k + 1) * NODES)), RINGS, SECTORS, 2)
    return Views(grid(0), grid(1), grid(2), view(u, (6NODES + 1):(6NODES + 2)))
end

"Share of the main reaction that is done, over a whole cell."
burnt_share(pair, now, c) =
    sum(pair.share[r] * (1 - now.main[r, s, c]) for r in 1:RINGS, s in 1:SECTORS)

mutable struct Heater
    power::Float64 # W, all around the first cell
end

function pair_rate!(du, u, (pair, heater, air), _)
    now, change = Views(u), Views(du)
    (; cell, outburst, share) = pair
    heat = zeros(eltype(u), RINGS, SECTORS, 2) # W into every node
    # Every part of a cell gets lighter as it burns.
    kept = [1 - outburst.lost_mass * (1 - main) for main in now.main]
    for c in 1:2
        conduct_inside!(heat, now, pair, kept, c)
        lose_to_air!(heat, now, pair, air, c)
    end
    cross_the_space!(heat, now, pair)
    heat[RINGS, :, 1] .+= heater.power / SECTORS
    for c in 1:2
        arriving = now.outside[c] / outburst.seconds
        warm_by_flame!(heat, pair, pair.caught * arriving, 3 - c)
        change.outside[c] = burn!(change, now, pair, kept, air, c) - arriving
    end
    for c in 1:2, s in 1:SECTORS, r in 1:RINGS
        change.temperature[r, s, c] +=
            heat[r, s, c] / (cell.mass * cell.heat_capacity * share[r] * kept[r, s, c])
    end
    return nothing
end

"What is left of a cell after pieces have been thrown out conducts less, too."
function conduct_inside!(heat, now, pair, kept, c)
    temperature = now.temperature
    for s in 1:SECTORS, r in 1:RINGS
        beside = mod1(s + 1, SECTORS)
        between = (kept[r, s, c] + kept[r, beside, c]) / 2
        flow = between * pair.around[r] * (temperature[r, s, c] - temperature[r, beside, c])
        heat[r, s, c] -= flow
        heat[r, beside, c] += flow
        r < RINGS || continue
        between = (kept[r, s, c] + kept[r + 1, s, c]) / 2
        flow = between * pair.outward[r] * (temperature[r, s, c] - temperature[r + 1, s, c])
        heat[r, s, c] -= flow
        heat[r + 1, s, c] += flow
    end
end

function lose_to_air!(heat, now, pair, air, c)
    (; cell, share) = pair
    top, side = pi * cell.radius^2, 2pi * cell.radius * cell.height / SECTORS
    away = c == 1 ? identity : opposite # each cell looks at the other with its first sector
    for s in 1:SECTORS, r in 1:RINGS
        area = top * share[r] + (r == RINGS && open_side(away(s)) ? side : 0.0)
        heat[r, s, c] -= area * loss_to_air(cell, now.temperature[r, s, c], air)
    end
end

function cross_the_space!(heat, now, pair)
    (; cell, across, facing) = pair
    between = STEFAN_BOLTZMANN / (2 / cell.emissivity - 1) * cell.height
    for s in 1:SECTORS
        across[s] > 0 || continue
        there = opposite(s)
        first, second = now.temperature[RINGS, s, 1], now.temperature[RINGS, there, 2]
        conductivity = 0.026 + 5.5e-5 * ((first + second) / 2 - 298.15)
        flow =
            conductivity * cell.height * across[s] * (first - second) +
            between * facing[s] * (first^4 - second^4)
        heat[RINGS, s, 1] -= flow
        heat[RINGS, there, 2] += flow
    end
end

function warm_by_flame!(heat, pair, power, c)
    (; cell, share, aim) = pair
    top, side = pi * cell.radius^2, 2cell.radius * cell.height
    top_share = top / (top + side)
    toward = c == 2 ? opposite : identity
    for s in 1:SECTORS
        for r in 1:RINGS
            heat[r, s, c] += power * top_share * share[r]
        end
        heat[RINGS, s, c] += power * (1 - top_share) * aim[toward(s)]
    end
end

"Runs the reactions of one cell and returns the heat that leaves it with gas and pieces, in W."
function burn!(change, now, pair, kept, air, c)
    (; cell, reactions, outburst, share, charge) = pair
    leaving = zero(eltype(now.temperature))
    for s in 1:SECTORS, r in 1:RINGS
        temperature = now.temperature[r, s, c]
        early, main = reaction_rates(reactions, temperature, now.early[r, s, c], now.main[r, s, c])
        warming = early * reactions.rise[1] + main * reactions.rise[2] * charge
        change.temperature[r, s, c] = warming
        change.early[r, s, c], change.main[r, s, c] = -early, -main
        outside = (outburst.vented + 1 - kept[r, s, c]) * warming
        thrown = outburst.lost_mass * main * (temperature - air)
        leaving += share[r] * (outside + thrown)
    end
    return leaving * cell.mass * cell.heat_capacity
end

"Seconds between the two fires, `Inf` without a second one, and the peak of the second cell in C."
function burn_pair(charge, spacing; outburst=Outburst(), watch=900.0, tolerance=1e-4)
    air = 20 + ZERO_CELSIUS
    pair, heater = Pair(charge, spacing; outburst), Heater(30.0)
    start = [fill(air, 2NODES); ones(4NODES); 0.0; 0.0]
    lit(c) = (u, _, _) -> burnt_share(pair, Views(u), c) - BURNT
    solve_until(event, u, seconds) = solve(
        ODEProblem(pair_rate!, u, (0.0, seconds), (pair, heater, air)), Rodas5P();
        callback=ContinuousCallback(event, terminate!), reltol=tolerance, abstol=tolerance,
    )
    first_fire = solve_until(lit(1), start, 3600.0)
    heater.power = 0.0
    after = solve_until(lit(2), first_fire.u[end], watch)
    second = after.t[end] < watch ? after.t[end] : Inf
    average(u) = sum(
        pair.share[r] * Views(u).temperature[r, s, 2] for r in 1:RINGS, s in 1:SECTORS
    )
    return (; seconds=second, peak=maximum(average, after.u) - ZERO_CELSIUS)
end
