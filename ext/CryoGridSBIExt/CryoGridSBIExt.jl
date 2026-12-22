module CryoGridSBIExt

@static if VERSION < v"1.9"
    using ..SimulationBasedInference  # included from CryoGrid via Requires
else
    using SimulationBasedInference
end

using CryoGrid

# external packages
using Dates
using IntervalSets
using ModelParameters

# resolve ambiguous import warning
using ModelParameters: params

import Random

include("utils.jl")

include("observables.jl")

include("priors.jl")

end
