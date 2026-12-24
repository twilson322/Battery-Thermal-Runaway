"""
Single battery cells and pairs of cells that catch fire, solved with adaptive stiff solvers. The
C++ engine burns whole packs with the numbers that are fitted here.
"""
module BatteryCell

using OrdinaryDiffEqRosenbrock, Optim, SciMLBase, Statistics

include("chemistry.jl")
include("single.jl")
include("pair.jl")
include("fit.jl")

end
