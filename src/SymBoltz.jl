module SymBoltz

using Reexport
@reexport using ModelingToolkit # re-export commonly used ModelingToolkit functions
using Symbolics, SymbolicUtils
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK, OrdinaryDiffEqTsit5
using OrdinaryDiffEqNonlinearSolve: NLNewton
using NonlinearSolve
using DiffEqCallbacks: SavedValues, SavingCallback
using OhMyThreads
using Base.Threads
using Setfield
using StaticArrays

# TODO: generate gravity equations
# TODO: modified gravity: coupled quintessence; DGP, parametrized framework, EFT of LSS, ...
# TODO: define components with @mtkmodel?
# TODO: try different AD sensitivity algorithms: https://docs.sciml.ai/SciMLSensitivity/stable/getting_started/
# TODO: connector systems for Compton scattering / recombination etc.

# TODO: descriptions
const τ, k, D = let
    τ = only(@independent_variables τ [description = "Conformal time"]) # conformal time in units of 1/H₀
    k = only(GlobalScope.(@parameters k = NaN [description = "Perturbation mode wavenumber"])) # perturbation wavenumber
    D = Differential(τ)
    τ, k, D
end

include("utils.jl")
include("interpolation.jl")
include("constants.jl")
include("models/metric.jl")
include("models/gravity.jl")
include("models/generic_species.jl")
include("models/baryons.jl")
include("models/photons.jl")
include("models/neutrinos.jl")
include("models/dark_matter.jl")
include("models/dark_energy.jl")
include("models/curvature.jl")
include("models/inflation.jl")
include("models/cosmologies.jl")
include("solve.jl")
include("quadrature.jl")
include("observables/distances.jl")
include("observables/fourier.jl")
include("observables/angular.jl")
include("parameters.jl")
include("plot.jl")

export RMΛ, ΛCDM, w0waCDM, QCDM, GRΛCDM, BDΛCDM
export CosmologyProblem, CosmologySolution
export background, perturbations, expandeq
export solve, solvebg, solvept, remake, remake_function, issuccess
export parameters_Planck18
export H100, k100, L100
export spectrum_primordial, spectrum_matter, spectrum_matter_nonlinear, spectrum_cmb, correlation_function, variance_matter, stddev_matter, los_integrate, source_grid, sound_horizon, time_drag, distance, distance_luminosity, SphericalBesselCache
export timeseries, today, isforwards, isbackwards
export AbstractInterpolator, BarycentricInterpolator, EquispacedInterpolator, LinearInterpolator, CubicSplineInterpolator, ChebyshevInterpolator, ChebyshevIntegerInterpolator, PiecewiseInterpolator, PiecewiseChebyshevInterpolator, order, interpolate, CubicFit, QuadraticFit, ZeroCurvBC
export lingrid, loggrid, asinhgrid, cosgrid, chebgrid, joingrids!, kτ0grid_default
export plot_interactive
export Quadrature, TrapezoidalQuadrature, SimpsonQuadrature, ClenshawCurtisQuadrature, GaussQuadrature, GaussKronrodQuadrature, nodes, weights, integrate

using PrecompileTools: @compile_workload
@compile_workload begin
    M = ΛCDM()
    p = parameters_Planck18(M)
    prob = CosmologyProblem(M, p)
    sol = solve(prob, 1.0)
end

end
