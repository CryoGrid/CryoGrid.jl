"""
    TemperatureProfileObservable(name::Symbol, zs::AbstractVector, tspan::NTuple{2,DateTime}, p::Period; kwargs...)

Create a `SimulatorObservable` that records temperature profiles at depths `zs` over `tspan`.
Requires `SimulationBasedInference` to be loaded.
"""
function TemperatureProfileObservable end

"""
    ActiveLayerThicknessObservable(name::Symbol, tspan::NTuple{2,DateTime}; samplerate=Hour(12), kwargs...)

Create a `SimulatorObservable` that records annual active layer thickness over `tspan`.
Requires `SimulationBasedInference` to be loaded.
"""
function ActiveLayerThicknessObservable end

"""
    LayerVarObservable(name::Symbol, layername::Symbol, varname::Symbol, grid::Grid, tspan::NTuple{2,DateTime}, p::Period=Day(1); kwargs...)

Create a `SimulatorObservable` for the state variable `varname` defined on `layername`.
Requires `SimulationBasedInference` to be loaded.
"""
function LayerVarObservable end

"""
    CryoGridPrior(params::CryoGridParams)

Construct a `PriorDistribution` from the `Param`s in `params`, populating the `prior` and `param_id` fields.
Requires `SimulationBasedInference` to be loaded.
"""
function CryoGridPrior end
