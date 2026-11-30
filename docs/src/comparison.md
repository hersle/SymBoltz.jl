# Comparison to CLASS

This page compares results from SymBoltz and the fantastic Einstein-Boltzmann solver [CLASS](https://github.com/lesgourg/class_public/) for the w₀wₐCDM model.

## Setup

```@example class
using SymBoltz
using CLASS
using DelimitedFiles
using DataInterpolations
using CairoMakie
using Printf

# lmax > 6 slows down AD examples below # TODO: increase when fast enough # hide
lmax = 6
reionization = true
Hswitch = 1
Heswitch = 6
M = w0waCDM(; lmax, reionization, Hswitch, Heswitch)
pars = merge(parameters_Planck18(M), Dict(
    M.X.w0 => -0.9,
    M.X.wa => 0.1,
    M.X.cₛ² => 0.9
))
h = pars[M.g.h] # needed later
prob = CosmologyProblem(M, pars)

function solve_class(pars, k = nothing)
    prob = CLASSProblem(
        "write_background" => "yes",
        "write_thermodynamics" => "yes",
        "background_verbose" => 2,
        "output" => "mPk, tCl, pCl, lCl", # need one to evolve perturbations

        "k_output_values" => isnothing(k) ? "" : k, # 1/Mpc
        "ic" => "ad",
        "modes" => "s",
        "gauge" => "newtonian",

        # metric
        "h" => pars[M.g.h],

        # photons
        "T_cmb" => pars[M.γ.T₀],
        "l_max_g" => lmax,
        "l_max_pol_g" => lmax,

        # baryons
        "Omega_b" => pars[M.b.Ω₀],
        "YHe" => pars[M.b.YHe],
        "recombination" => "recfast", # TODO: HyREC
        "recfast_Hswitch" => Hswitch,
        "recfast_Heswitch" => Heswitch,
        "reio_parametrization" => reionization ? "reio_camb" : "reio_none",

        # cold dark matter
        "Omega_cdm" => pars[M.c.Ω₀],

        # neutrinos
        "N_ur" => SymBoltz.have(M, :ν) ? pars[M.ν.N] : 0.0,
        "N_ncdm" => SymBoltz.have(M, :h) ? 1 : 0,
        "deg_ncdm" => SymBoltz.have(M, :h) ? pars[M.h.N] : 0,
        "m_ncdm" => SymBoltz.have(M, :h) ? pars[M.h.m_eV] : 0.0, # in eV/c^2
        "T_ncdm" => SymBoltz.have(M, :h) ? (4/11)^(1/3) : 0.0,
        "l_max_ur" => lmax,
        "l_max_ncdm" => lmax,

        # primordial power spectrum
        "ln_A_s_1e10" => pars[M.I.ln_As1e10],
        "n_s" => pars[M.I.ns],

        # w0wa dark energy
        "Omega_Lambda" => 0.0, # unspecified
        "w0_fld" => SymBoltz.have(M, :X) ? pars[M.X.w0] : -1.0,
        "wa_fld" => SymBoltz.have(M, :X) ? pars[M.X.wa] : 0.0,
        "cs2_fld" => SymBoltz.have(M, :X) ? pars[M.X.cₛ²] : 1.0,
        "use_ppf" => SymBoltz.have(M, :X) ? "no" : "yes", # use full equations (must be yes with CC to prevent crash)

        # other stuff
        "Omega_k" => SymBoltz.have(M, :K) ? pars[M.K.Ω₀] : 0.0, # curvature
        "Omega_scf" => 0.0,
        "Omega_dcdmdr" => 0.0,

        # approximations (see include/precisions.h)
        "tight_coupling_approximation" => 5, # compromise_CLASS; cannot turn off, and more accurate second_order_CLASS is incompatible with newtonian gauge
        "tight_coupling_trigger_tau_c_over_tau_h" => 1e-2, # cannot turn off?
        "tight_coupling_trigger_tau_c_over_tau_k" => 1e-3, # cannot turn off
        "radiation_streaming_approximation" => 3, # turns off RSA
        "ur_fluid_approximation" => 3, # turns off UFA
        "ncdm_fluid_approximation" => 3, # turns off NCDM fluid approximation

        # precision (restore more accurate pre-v3.4.3 defaults)
        "evolver" => 1, # ndf15
        "tol_perturbations_integration" => 1e-5,
        "k_step_sub" => 0.05,
        "k_step_transition" => 0.2,

        #"l_max_scalars" => 1500,
        #"temperature_contributions" => "pol",
    )
    return solve(prob)
end

k = 1e1 # 1/Mpc
sol1 = solve_class(pars, k)
sol2 = solve(prob, k * (L100/h)) # convert from 1/Mpc to H₀/c

function plot_compare(x1s, x2s, y1s, y2s, xlabel, ylabels; lgx=false, lgy=false, common=false, errtype=:auto, errlim=NaN, tol = nothing, kwargs...)
    if !(ylabels isa AbstractArray)
        y1s = [y1s]
        y2s = [y2s]
        ylabels = [ylabels]
    end

    xplot(x) = lgx ? log10.(abs.(x)) : x
    yplot(y) = lgy ? log10.(abs.(y)) : y
    xlab(x) = lgx ? "lg(|$x|)" : x
    ylab(y) = lgy ? "lg(|$y|)" : y

    fig = Figure(width = 800, height = 600)
    ax1 = Axis(fig[2:3, 1]; xticklabelsvisible = false)
    ax2 = Axis(fig[4, 1]; xlabel = xlab(xlabel), yminorticks = IntervalsBetween(10), yminorgridvisible = true)
    maxerr = 0.0
    xlims = (NaN, NaN)
    linewidth = 2
    lines!(ax1, [NaN]; color = :black, linewidth, linestyle = :solid, label = "CLASS") # dummy for legend entry
    lines!(ax1, [NaN]; color = :black, linewidth, linestyle = :dash, label = "SymBoltz") # dummy for legend entry
    for (i, (y1, y2, ylabel)) in enumerate(zip(y1s, y2s, ylabels))
        x1, x2 = x1s, x2s
        x1min, x1max = extrema(x1)
        x2min, x2max = extrema(x2)

        plotx1 = xplot(x1) # https://discourse.julialang.org/t/makie-axis-limits-with-inf/85784
        plotx2 = xplot(x2)
        ploty1 = replace!(yplot(y1), -Inf => NaN, Inf => NaN)
        ploty2 = replace!(yplot(y2), -Inf => NaN, Inf => NaN)
        color = Makie.wong_colors()[i]
        lines!(ax1, plotx1, ploty1; color, alpha = 0.6, linewidth, linestyle = :solid)
        lines!(ax1, plotx2, ploty2; color, alpha = 0.6, linewidth, linestyle = :dash)
        lines!(ax1, [NaN]; color, linewidth, label = ylab(ylabel)) # dummy for legend entry

        if i == 1
            xlims = (x1min, x1max) # initialize so not NaN
        end
        xlims = if common
            (max(xlims[1], x1min, x2min), min(xlims[2], x1max, x2max))
        else
            (min(xlims[1], x1min, x2min), max(xlims[2], x1max, x2max))
        end

        xmin = max(x1min, x2min) # need common times to compare error
        xmax = min(x1max, x2max) # need common times to compare error
        i1s = xmin .≤ x1 .≤ xmax # select x values in common range and exclude points too close in time (probably due to CLASS switching between approximation schemes)
        i2s = xmin .≤ x2 .≤ xmax # select x values in common range
        x1 = x1[i1s]
        x2 = x2[i2s]
        y1 = y1[i1s]
        y2 = y2[i2s]
        x = x2 # compare ratios at SymBoltz' times
        y1 = LinearInterpolation(y1, x1; extrapolation = ExtrapolationType.Linear).(x) # TODO: use built-in CosmoloySolution interpolation
        y2 = LinearInterpolation(y2, x2; extrapolation = ExtrapolationType.Linear).(x)

        if !isnothing(tol)
            msg = @sprintf("Maximum absolute difference for %s: %e\n", ylabel, maximum(abs.(y1.-y2)))
            println(msg)
            @assert all(isapprox.(y1, y2; atol = tol)) "$ylabel does not match within absolute tolerance $tol. $msg."
        end

        # Compare absolute error if quantity crosses zero, otherwise relative error (unless overridden)
        abserr = (errtype == :abs) || (errtype == :auto && (any(y1 .<= 0) || any(y2 .<= 0)))
        if abserr
            err = y2 .- y1
            ylabel = "SymBoltz - CLASS"
        else
            err = y2 ./ y1 .- 1
            ylabel = "SymBoltz / CLASS - 1"
        end
        ax2.ylabel = ylabel
        maxerr = max(maxerr, maximum(abs.(err)))
        lines!(ax2, xplot(x), err; color, alpha = 1.0, linewidth)
    end

    # write maximum error like a * 10^b (for integer a and b)
    if isnan(errlim)
        b = floor(log10(maxerr))
        a = ceil(maxerr / 10^b)
        errlim = a * 10^b
    end
    Makie.ylims!(ax2, (-errlim, +errlim))

    xlims = xplot.(xlims) # transform to log?
    Makie.xlims!(ax1, xlims)
    Makie.xlims!(ax2, xlims)

    #axislegend(ax1)
    fig[1, 1] = Legend(fig, ax1; padding = (0, 0, 0, 0), margin = (0, 0, 0, 0), framevisible = false, orientation = :horizontal)

    return fig
end
nothing # hide
```
```@raw html
</details>
```

## Background

### Conformal time
```@example class
a1 = (1 ./ (sol1["background"][:,"z"] .+ 1))
a2 = sol2[M.g.a]
τ1 = sol1["background"][:,"conf. time [Mpc]"]
τ2 = sol2[M.τ] * (L100/h)
plot_compare(a1, a2, τ1, τ2, "a", "τ"; tol = 8e-3)
```
### Hubble function
```@example class
E1 = sol1["background"][:,"H [1/Mpc]"]./sol1["background"][end,"H [1/Mpc]"]
E2 = sol2[M.g.H]
plot_compare(a1, a2, E1, E2, "a", "E"; lgx=true, lgy=true, tol = 4e8)
```
### Energy densities
```@example class
ρ1 = map(s -> sol1["background"][:,"(.)rho_$s"], ["g", "ur", "cdm", "b", "fld", "ncdm[0]"])
ρ2 = map(s -> sol2[s.ρ] * 8π/3/(L100/h)^2, [M.γ, M.ν, M.c, M.b, M.X, M.h])
plot_compare(a1, a2, ρ1, ρ2, "a", ["ργ", "ρb", "ρc", "ρX", "ρν", "ρh"]; lgx=true, lgy=true, tol = 4e15)
```
### Equations of state
```@example class
wh1 = sol1["background"][:,"(.)p_ncdm[0]"] ./ sol1["background"][:,"(.)rho_ncdm[0]"]
wh2 = sol2[M.h.w]
wX1 = sol1["background"][:,"(.)w_fld"]
wX2 = sol2[M.X.w]
plot_compare(a1, a2, [wh1, wX1], [wh2, wX2], "a", ["wh", "wX"]; lgx=true, tol = 3e-4)
```
### Photon-baryon sound horizon
```@example class
rs1 = sol1["background"][:,"comov.snd.hrz."]
rs2 = sound_horizon(sol2) .* (L100/h)
plot_compare(a1, a2, rs1, rs2, "a", "rₛ"; lgx = true, tol = 2e-3)
```
### Luminosity distance
```@example class
DL1 = sol1["background"][:,"lum. dist."]
DL2 = distance(:L, sol2, sol2[M.τ]) .* (L100/h) # L for luminosity
plot_compare(a1, a2, DL1, DL2, "a", "DL"; lgx=true, lgy=true, tol = 3e6)
```

## Thermodynamics

### Optical depth derivative
```@example class
a1 = reverse(sol1["thermodynamics"][:,"scale factor a"])
a2 = sol2[M.g.a]
dκ1 = reverse(sol1["thermodynamics"][:,"kappa' [Mpc^-1]"])
dκ2 = -sol2[M.b.κ̇] / (L100/h)
plot_compare(a1, a2, dκ1, dκ2, "a", "κ̇"; lgx=true, lgy=true, tol = 2e3)
```
### Optical depth exponential
```@example class
expmκ1 = reverse(sol1["thermodynamics"][:,"exp(-kappa)"])
expmκ2 = sol2[M.b.I]
plot_compare(a1, a2, expmκ1, expmκ2, "a", "exp(-κ)"; lgx=true, tol = 3e-5)
```
### Visibility function
```@example class
v1 = reverse(sol1["thermodynamics"][:,"g [Mpc^-1]"])
v2 = sol2[M.b.v] / (L100/h)
plot_compare(a1, a2, v1, v2, "a", "v"; lgx=true, lgy=false, tol = 2e-6)
```
### Free electron fraction
```@example class
Xe1 = reverse(sol1["thermodynamics"][:,"x_e"])
Xe2 = sol2[M.b.Xe]
plot_compare(a1, a2, Xe1, Xe2, "a", "Xe"; lgx=true, lgy=false, tol = 4e-4)
```
### Baryon temperature
```@example class
Tb1 = reverse(sol1["thermodynamics"][:,"Tb [K]"])
Tb2 = sol2[M.b.T]
dTb1 = reverse(sol1["thermodynamics"][:,"dTb [K]"])
dTb2 = sol2[M.b.DT] ./ -sol2[M.g.H] # convert my dT/dt̂ to CLASS' dT/dz = -1/H * dT/dt
plot_compare(a1, a2, [Tb1, dTb1], [Tb2, dTb2], "a", ["Tb", "dTb"]; lgx=true, lgy=true, tol = 6e0)
```
### Baryon equation of state
```@example class
# baryon equation of state parameter (e.g. https://arxiv.org/pdf/1906.06831 eq. (B10))
wb1 = reverse(sol1["thermodynamics"][:,"w_b"])
wb2 = sol2[SymBoltz.kB*M.b.T/M.b.μc²]
plot_compare(a1, a2, wb1, wb2, "a", "wb"; lgx=true, lgy=true, tol = 3e-10)
```
### Baryon sound speed
```@example class
csb²1 = reverse(sol1["thermodynamics"][:,"c_b^2"])
csb²2 = sol2[M.b.cₛ²]
plot_compare(a1, a2, csb²1, csb²2, "a", "csb²"; lgx=true, lgy=true, tol = 4e-10)
```

## Perturbations

### Metric potentials
```@example class
a1 = sol1["perturbations_k0_s"][:,"a"]
a2 = sol2[1, M.g.a]
Φ1, Ψ1 = sol1["perturbations_k0_s"][:,"phi"], sol1["perturbations_k0_s"][:,"psi"]
Φ2, Ψ2 = sol2[1, M.g.Φ], sol2[1, M.g.Ψ]
plot_compare(a1, a2, [Φ1, Ψ1], [Φ2, Ψ2], "a", ["Ψ", "Φ"]; lgx=true, tol = 3e-4)
```
### Energy overdensities
```@example class
δ1 = map(s -> sol1["perturbations_k0_s"][:,"delta_$s"], ["b", "cdm", "g", "ur", "ncdm[0]"])
δ2 = map(s -> sol2[1, s.δ], [M.b, M.c, M.γ, M.ν, M.h])
plot_compare(a1, a2, δ1, δ2, "a", ["δb", "δc", "δγ", "δν", "δh"]; lgx=true, lgy=true, tol = 4e2)
```
### Momenta
```@example class
θ1 = map(s -> sol1["perturbations_k0_s"][:,"theta_$s"], ["b", "cdm", "g", "ur", "ncdm[0]"])
θ2 = map(s -> sol2[1, s.θ] / (L100/h), [M.b, M.c, M.γ, M.ν, M.h])
plot_compare(a1, a2, θ1, θ2, "a", ["θb", "θc", "θγ", "θν", "θh"]; lgx=true, lgy=true, tol = 5e-2)
```
### Dark energy overdensity
```@example class
δρX1 = sol1["perturbations_k0_s"][:,"delta_rho_fld"]
δρX2 = sol2[1, M.X.δ*M.X.ρ] * 8π/3/(L100/h)^2
plot_compare(a1, a2, δρX1, δρX2, "a", "δρX"; lgx=true, lgy=true, tol = 2e-7)
```
### Dark energy momentum
```@example class
pX1 = sol1["perturbations_k0_s"][:,"rho_plus_p_theta_fld"]
pX2 = sol2[1, (M.X.ρ+M.X.P)*M.X.θ * 8π/3/(L100/h)^3]
plot_compare(a1, a2, pX1, pX2, "a", "pX"; lgx=true, lgy=true, tol = 8e-8)
```
### Shear stresses
```@example class
σ1 = [sol1["perturbations_k0_s"][:,"shear_g"], sol1["perturbations_k0_s"][:,"shear_ur"]]
σ2 = [sol2[1, M.γ.σ], sol2[1, M.ν.F[2]/2]]
plot_compare(a1, a2, σ1, σ2, "a", ["σγ", "σν"]; lgx=true, tol = 5e-4)
```
### Polarization
```@example class
P1 = map(n -> sol1["perturbations_k0_s"][:,"G_g_$n"], 0:2)
P2 = [sol2[1, var] for var in [M.γ.G0, M.γ.G[1], M.γ.G[2]]]
plot_compare(a1, a2, P1, P2, "a", ["P0", "P1", "P2"]; lgx=true, tol = 5e-5)
```

## Matter power spectrum
```@example class
function P_class(pars)
    sol = solve_class(pars)
    h = pars[M.g.h]
    k = sol["pk"][:,"k (h/Mpc)"] * h
    P = sol["pk"][:,"P (Mpc/h)^3"] / h^3
    return k, P
end
function P_class(k, pars)
    k′, P′ = P_class(pars)
    P = exp.(LinearInterpolation(log.(P′), log.(k′)).(log.(k)))
    return P
end
k, P1 = P_class(pars)
P1 = P1[k .> 9e-5]
k = k[k .> 9e-5]
P2 = spectrum_matter(prob, k * (L100/h)) * (L100/h)^3 # convert from 1/Mpc to H₀/c
plot_compare(k, k, P1, P2, "k/Mpc⁻¹", "P/Mpc³"; lgx = true, lgy = true, tol = 2e1)
```
```@example class
using ForwardDiff, FiniteDiff

vary = [M.g.h, M.c.Ω₀, M.b.Ω₀]
p0 = [pars[par] for par in vary]
probf = remake_function(prob, vary)
k = 10 .^ range(-3, 0, length=100) # 1/Mpc
Pk_class(p; kw...) = P_class(k, merge(pars, Dict(vary .=> p)); kw...)
Pk(p; kw...) = spectrum_matter(probf(p), k * (L100/p[1]); kw...) * (L100/p[1])^3

∂Pk1_∂p = FiniteDiff.finite_difference_jacobian(Pk_class, p0, Val{:central}; relstep = 1e-3) # smaller relstep is noisier
∂Pk2_∂p = ForwardDiff.jacobian(Pk, p0)

plot_compare(k, k, eachcol(∂Pk1_∂p), eachcol(∂Pk2_∂p), "k/Mpc⁻¹", ["∂(P)/∂($(replace(string(par), "₊" => ".")))" for par in vary]; lgx = true, tol = 5e3)
```

## CMB power spectrum
```@example class
function Dl_class(modes, l, pars)
    sol = solve_class(pars)
    lout = sol["cl"][:,"l"]
    Dl = [sol["cl"][:,string(mode)] for mode in modes]
    i = findall(l′ -> l′ in l, lout)
    Dl = [Dl[j][i] for j in eachindex(modes)]
    return stack(Dl)
end

l = 20:2000 # CLASS default is lmax = 2500
jl = SphericalBesselCache(PiecewiseChebyshevInterpolator((2.0, 100.0, 2000.0), (20, 80)))
Dl(p; kw...) = spectrum_cmb([:TT, :TE, :EE, :ψψ, :ψT, :ψE], probf(p), jl, l; normalization = :Dl, kw...)

Dl1 = Dl_class([:TT, :TE, :EE, :phiphi, :TPhi, :Ephi], l, pars)
Dl2 = Dl(p0)
plot_compare(l, l, Dl1[:, 1], Dl2[:, 1], "l", "Dₗ(TT)"; tol = 2e-12)
```
```@example class
plot_compare(l, l, Dl1[:, 2], Dl2[:, 2], "l", "Dₗ(TE)"; tol = 4e-14)
```
```@example class
plot_compare(l, l, Dl1[:, 3], Dl2[:, 3], "l", "Dₗ(EE)"; tol = 8e-15)
```
```@example class
plot_compare(l, l, Dl1[:, 4], Dl2[:, 4], "l", "Dₗ(ψψ)"; tol = 4e-13)
```
```@example class
plot_compare(l, l, Dl1[:, 5], Dl2[:, 5], "l", "Dₗ(ψT)"; tol = 6e-13)
```
```@example class
plot_compare(l, l, Dl1[:, 6], Dl2[:, 6], "l", "Dₗ(ψE)"; tol = 6e-14)
```
```@example class
modes = [:TT, :TE, :EE]

Dl(p; kw...) = spectrum_cmb(modes, probf(p), jl, l; normalization = :Dl, kw...)
Dl_class(p; kw...) = Dl_class(modes, l, merge(pars, Dict(vary .=> p)); kw...)

∂Dl1_∂p = FiniteDiff.finite_difference_jacobian(Dl_class, p0, Val{:central}; relstep = 1e-3)
∂Dl2_∂p = ForwardDiff.jacobian(Dl, p0)

# returned matrices have size (length(l)*length(modes), length(vary)); reshape to (length(l), length(modes), length(vary))
∂Dl1_∂p_3d = reshape(∂Dl1_∂p, (length(l), length(modes), length(vary)))
∂Dl2_∂p_3d = reshape(∂Dl2_∂p, (length(l), length(modes), length(vary)))

plot_compare(l, l, eachcol(∂Dl1_∂p_3d[:,1,:]), eachcol(∂Dl2_∂p_3d[:,1,:]), "l", ["∂(Dₗ)/∂($(replace(string(par), "₊" => "."))) (TT)" for par in vary]; tol = 8e-11)
```
```@example class
plot_compare(l, l, eachcol(∂Dl1_∂p_3d[:,2,:]), eachcol(∂Dl2_∂p_3d[:,2,:]), "l", ["∂(Dₗ)/∂($(replace(string(par), "₊" => "."))) (TE)" for par in vary]; tol = 1e-11)
```
```@example class
plot_compare(l, l, eachcol(∂Dl1_∂p_3d[:,3,:]), eachcol(∂Dl2_∂p_3d[:,3,:]), "l", ["∂(Dₗ)/∂($(replace(string(par), "₊" => "."))) (EE)" for par in vary]; tol = 2e-12)
```

