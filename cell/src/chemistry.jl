# Two reactions of a 5 Ah 21700 cell with a nickel-rich cathode, measured in a calorimeter by Chen
# and others (2020). The first breaks the film on the anode, the second is the runaway itself.

const ZERO_CELSIUS = 273.15
const GAS_CONSTANT = 8.314462618      # J/(mol K)
const STEFAN_BOLTZMANN = 5.670374419e-8

Base.@kwdef struct Cell
    mass::Float64 = 0.0687            # kg
    heat_capacity::Float64 = 813.0    # J/(kg K), core and steel can together
    radius::Float64 = 0.0105          # m
    height::Float64 = 0.070
    emissivity::Float64 = 0.8
    across_layers::Float64 = 0.998    # W/(m K), from the core outward
    along_layers::Float64 = 25.8      # W/(m K), around the cell
    can_conductance::Float64 = 2.8e-3 # W/K, thickness times conductivity of the steel can
end

Base.@kwdef struct Reactions
    frequency::NTuple{2,Float64} = (1.124e14, 6.387e11)        # 1/s
    activation_energy::NTuple{2,Float64} = (1.351e5, 1.316e5)  # J/mol
    main_order::Float64 = 7.5
    rise::NTuple{2,Float64} = (55.0, 1.136 * 619.1)            # K that each one heats the cell by
end

speed(r::Reactions, k, temperature) =
    r.frequency[k] * exp(-r.activation_energy[k] / (GAS_CONSTANT * temperature))

"How fast the two reactants are used up, per second."
function reaction_rates(r::Reactions, temperature, early_left, main_left)
    early = speed(r, 1, temperature) * max(early_left, 0)
    main = speed(r, 2, temperature) * max(main_left, 0)^r.main_order
    return early, main
end

"Heat from a surface to still air, by rising warm air and by radiation, in W/m2."
function loss_to_air(cell::Cell, temperature, air)
    difference = temperature - air
    # Air that rises along a short upright cylinder. The small number keeps the slope finite at 0.
    rising = 0.941145 * ((difference^2 + 1e-6)^0.175) / cell.height^0.35
    return rising * difference + cell.emissivity * STEFAN_BOLTZMANN * (temperature^4 - air^4)
end
