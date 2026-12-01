using SymBoltz, Plots, LinearAlgebra, Printf, Statistics
Plots.default(dpi = 96, colorbar = nothing, framestyle = :box, grid = false, guidefontsize = 12, tickfontsize = 10, legendfontsize = 10)
M = ΛCDM()
pars = parameters_Planck18(M)
prob = CosmologyProblem(M, pars)

ks = lingrid(1e-2, 2e3; length = 500)
sol = solve(prob, ks; ptsaveat = timeseries) # save perturbations only at background times (enough for surface plots) to save memory
τi, τrec, τ0 = SymBoltz.default_tgrid(sol) # τrec at the peak of the visibility function
τs = timeseries(sol) # background time points

# Solve perturbations for the wavenumbers kinterp, then interpolate sources Ss from the ODE solutions to the grid (τs, ks)
# Save perturbations only at τs, since dense solutions for hundreds of modes take several GB of memory
function sources(Ss, τs, ks, kinterp = ks; tol = 1e-7)
    sol = solve(prob, kinterp; ptreltol = tol, ptabstol = tol, ptsaveat = τs)
    return sol(Ss, τs, ks) # (τ, k) for one source, (S, τ, k) for a vector of sources
end

ST = (M.k*M.χ)*M.ST
SE = (M.k*M.χ)^2*M.SE
SM = M.m.Δ
SL = -(M.g.Φ+M.g.Ψ)
STtitle = "k⋅χ⋅Sᵀ(τ,k)"
SEtitle = "(k⋅χ)²⋅Sᴱ(τ,k)"
SMtitle = "Sᴹ(τ,k)"
SLtitle = "Sᴸ(τ,k)"
pT = surface(sol, log10(M.g.a), M.k, ST; ylabel = "k / (H₀/c)", xlims = (-3.2, -2.8), xticks = -3.2:0.1:-2.9, ylims = (0, 2000), zticks = nothing, zlabel = nothing, title = STtitle, cam = (40, 25), seriescolor = :plasma, size = (500, 500), margin = -10*Plots.mm, tickfontsize = 14, guidefontsize = 16, titlefontsize = 18)
pE = surface(sol, log10(M.g.a), M.k, SE; ylabel = "k / (H₀/c)", xlims = (-3.2, -2.8), xticks = -3.2:0.1:-2.9, ylims = (0, 2000), zticks = nothing, zlabel = nothing, title = SEtitle, cam = (40, 25), seriescolor = :plasma, size = (500, 500), margin = -10*Plots.mm, tickfontsize = 14, guidefontsize = 16, titlefontsize = 18)
pM = surface(sol, log10(M.g.a), M.k, SM; ylabel = "k / (H₀/c)", xlims = (-2.5, 0), xticks = -2.5:0.5:-0.5, ylims = (0, 2000), zticks = nothing, zlabel = nothing, title = SMtitle, cam = (40, 25), seriescolor = :plasma, size = (500, 500), margin = -10*Plots.mm, tickfontsize = 14, guidefontsize = 16, titlefontsize = 18)
pL = surface(sol, log10(M.g.a), M.k, SL; ylabel = "k / (H₀/c)", xlims = (-5, 0), xticks = -5:1:-1, zticks = nothing, zlabel = nothing, title = SLtitle, cam = (40, 25), seriescolor = :plasma, size = (500, 500), margin = -10*Plots.mm, tickfontsize = 14, guidefontsize = 16, titlefontsize = 18)
savefig(pT, "papers/paper2_chebyshev/figures/ST.pdf")
savefig(pE, "papers/paper2_chebyshev/figures/SE.pdf")
savefig(pM, "papers/paper2_chebyshev/figures/SM.pdf")
savefig(pL, "papers/paper2_chebyshev/figures/SL.pdf")

# Resample sorted points xs to N points uniform in their cumulative count (linear interpolation in the index)
function resample(xs, N)
    js = range(1, length(xs); length = N)
    is = min.(floor.(Int, js), length(xs) - 1)
    return @. xs[is] + (js - is) * (xs[is+1] - xs[is])
end

# CLASS-like cubic spline k-interpolation grid, resampled to N points
function CLASSCubicSplineWavenumberInterpolator(
    kmin, kmax, N;
    k_step_super = 0.002, k_step_sub = 0.05, k_step_transition = 0.2, k_step_super_reduction = 0.1
)
    # 1) construct native CLASS k-sampling grid
    c_H0_Mpc = 2997.92458 / 0.6736 # c/H₀ ≈ 4451 Mpc for the h in parameters_Planck18
    rs_rec = 144.43 / c_H0_Mpc # sound horizon at recombination ≈ 0.032 c/H₀ (144.43 Mpc)
    krec = 2π / rs_rec # ≈ 194 H₀/c
    ks = [kmin]
    while ks[end] < kmax
        k = ks[end]
        step = (k_step_super + 0.5 * (tanh((k - krec) / krec / k_step_transition) + 1) * (k_step_sub - k_step_super)) * krec
        step *= (k^2 + 1) / (k^2 + 1 / k_step_super_reduction) # refine towards k → 0 (scale2 = 1 for K = 0)
        push!(ks, k + step)
    end
    ks[end] = kmax # snap the overshooting last point onto the requested endpoint

    # 2) resample native k-grid (down) to N requested k-values
    ks = resample(ks, N)

    return CubicSplineInterpolator(ks; bc = CubicFit())
end

# Cubic spline k-interpolation grid with N points uniform in log(k + k0): linear for k ≪ k0, logarithmic for k ≫ k0
function LogShiftedCubicSplineWavenumberInterpolator(kmin, kmax, N; k0 = 1000.0)
    ks = exp.(lingrid(log(kmin + k0), log(kmax + k0); length = N)) .- k0
    ks[begin], ks[end] = kmin, kmax # remove floating point error
    return CubicSplineInterpolator(ks; bc = CubicFit())
end

# CLASS-like cubic spline l-interpolation grid (like transfer_get_l_list in CLASS), resampled to N points
function CLASSCubicSplineMultipoleInterpolator(lmin, lmax, N; l_logstep = 1.12, l_linstep = 40)
    ls = [lmin]
    while ls[end] < lmax
        l = ls[end]
        push!(ls, l + min(max(floor(Int, l * (l_logstep - 1)), 1), l_linstep)) # logarithmic steps, until they exceed linear steps
    end
    ls[end] = lmax # snap the overshooting last point onto the requested endpoint
    ls = resample(ls, N)
    return CubicSplineInterpolator(ls; bc = CubicFit())
end

function plot_convergence(S, τs, ks_raw; tol = 1e-7, klengths = 16:16:256, kwargs...)
    Ss_raw = sources(S, τs, ks_raw; tol)
    norms_cheb = Float64[]
    norms_cub = Float64[]
    norms_cub_at_cheb = Float64[]
    norms_class = Float64[]
    norms_logshift = Float64[]
    # RMS error as trapezoid integral over k and log(a) (not equal weight per adaptive time step)
    lnas = sol(log(M.g.a), τs)
    quadt = TrapezoidalQuadrature(lnas)
    quadk = TrapezoidalQuadrature(ks_raw)
    error(Ss) = sqrt(quadt([quadk(abs2.(row), ks_raw[begin], ks_raw[end]) for row in eachrow(Ss .- Ss_raw)], lnas[begin], lnas[end]) / ((lnas[end] - lnas[begin]) * (ks_raw[end] - ks_raw[begin])))
    for klength in klengths
        # 1) Chebyshev interpolation at chebyshev k-nodes
        kgrid_cheb = ChebyshevInterpolator(ks_raw[begin], ks_raw[end], klength - 1)
        Ss = sources(S, τs, ks_raw, kgrid_cheb; tol)
        push!(norms_cheb, error(Ss))

        # 2) Cubic spline interpolation at uniform k-nodes
        kgrid_cub = CubicSplineInterpolator(range(ks_raw[begin], ks_raw[end], klength); bc = CubicFit())
        Ss = sources(S, τs, ks_raw, kgrid_cub; tol)
        push!(norms_cub, error(Ss))

        # 3) Cubic spline interpolation, but at Chebyshev nodes (to rule out effect of k-point selection)
        kgrid = CubicSplineInterpolator(kgrid_cheb.xs; bc = CubicFit()) # to ascending order
        Ss = sources(S, τs, ks_raw, kgrid; tol)
        push!(norms_cub_at_cheb, error(Ss))

        # 4) Cubic spline interpolation at CLASS-like k-nodes
        kgrid_class = CLASSCubicSplineWavenumberInterpolator(ks_raw[begin], ks_raw[end], klength)
        Ss = sources(S, τs, ks_raw, kgrid_class; tol)
        push!(norms_class, error(Ss))

        # 5) Cubic spline interpolation at k-nodes uniform in log(k + k0)
        kgrid_logshift = LogShiftedCubicSplineWavenumberInterpolator(ks_raw[begin], ks_raw[end], klength)
        Ss = sources(S, τs, ks_raw, kgrid_logshift; tol)
        push!(norms_logshift, error(Ss))
    end
    return plot(klengths, [norms_cheb, norms_cub, norms_cub_at_cheb, norms_class, norms_logshift]; xticks = klengths, yscale = :log10, xlabel = "number of k-points", ylabel = "‖S(interp) - S(direct)‖", marker = :circle, label = ["Chebyshev (Chebyshev grid)" "cubic spline (equispaced grid)" "cubic spline (Chebyshev grid)" "cubic spline (CLASS grid)" "cubic spline (log(k+k₀) grid)"], title = "S(τ, k) = $S", kwargs...)
end
pT = plot_convergence(ST, τs[begin:end-1], lingrid(1, 2500; length = 500); yticks = 10.0 .^ (-1:4)) # multiply by χ to smooth out χ=0-behavior
pE = plot_convergence(SE, τs[begin:end-1], lingrid(1, 2500; length = 500); yticks = 10.0 .^ (-6:0))
pM = plot_convergence(SM, τs[begin:end-1], lingrid(1, 2500; length = 500); yticks = 10.0 .^ (-6:0))
pL = plot_convergence(SL, τs[begin:end-1], lingrid(1, 2500; length = 500); yticks = 10.0 .^ (-9:0))

# Plot in one figure, with a shared legend in an empty subplot on top
plegend = plot(fill(NaN, 1, 5); label = permutedims(pT.series_list .|> s -> s[:label]), marker = :circle, framestyle = :none, legend_position = :outertop, legend_columns = 3)
p = plot(
    plegend,
    plot(pT; title = STtitle, ylabel = "error", legend = nothing, left_margin = 7*Plots.mm),
    plot(pE; title = SEtitle, ylabel = nothing, legend = nothing),
    plot(pM; title = SMtitle, ylabel = nothing, legend = nothing),
    plot(pL; title = SLtitle, ylabel = nothing, legend = nothing);
    xticks = 0:64:256, xlabel = "number of interpolation points",
    bottom_margin = 7*Plots.mm, top_margin = 3*Plots.mm, right_margin = 6*Plots.mm,
    size = (1400, 425), layout = @layout([a{0.01h}; grid(1, 4)]), yticks = 10.0 .^ (-10:10),
)
savefig(p, "papers/paper2_chebyshev/figures/conv.pdf")

# Plot heatmap of errors for Chebyshev vs cubic splines
function plot_heatmap_errors(S, τs, ks, kgrid1, kgrid2, kgrid3, kgrid4; xvar = τ, tol = 1e-7, kwargs...)
    Ss = sources(S, τs, ks; tol)
    Ss1 = sources(S, τs, ks, kgrid1; tol)
    Ss2 = sources(S, τs, ks, kgrid2; tol)
    Ss3 = sources(S, τs, ks, kgrid3; tol)
    Ss4 = sources(S, τs, ks, kgrid4; tol)
    title = "log10(S(interp)-S(direct)): S=$S"
    p1 = heatmap(sol(xvar, τs), ks, transpose(max.(log10.(abs.(Ss1 .- Ss)), -300.0)); title, xlabel = xvar, kwargs...)
    p2 = heatmap(sol(xvar, τs), ks, transpose(max.(log10.(abs.(Ss2 .- Ss)), -300.0)); title, xlabel = xvar, kwargs...)
    p3 = heatmap(sol(xvar, τs), ks, transpose(max.(log10.(abs.(Ss3 .- Ss)), -300.0)); title, xlabel = xvar, kwargs...)
    p4 = heatmap(sol(xvar, τs), ks, transpose(max.(log10.(abs.(Ss4 .- Ss)), -300.0)); title, xlabel = xvar, kwargs...)
    return p1, p2, p3, p4
end
kgrid_cheb = ChebyshevInterpolator(1.0, 2000.0, 100 - 1)
kgrid_cub = CubicSplineInterpolator(lingrid(1.0, 2000.0; length = 100); bc = CubicFit())
kgrid_cubcheb = CubicSplineInterpolator(kgrid_cheb.xs; bc = CubicFit())
kgrid_class = CLASSCubicSplineWavenumberInterpolator(1.0, 2000.0, 100)
pTcheb, pTcub, pTcubcheb, pTclass = plot_heatmap_errors(ST, τs, lingrid(1, 2000; length = 500), kgrid_cheb, kgrid_cub, kgrid_cubcheb, kgrid_class; ylabel = "k / (H₀/c)", clims = (-5.5,  0.5), cbar = true, xvar = log10(M.g.a), xlims = (-3.4, 0.0))
pEcheb, pEcub, pEcubcheb, pEclass = plot_heatmap_errors(SE, τs, lingrid(1, 2000; length = 500), kgrid_cheb, kgrid_cub, kgrid_cubcheb, kgrid_class; ylabel = "k / (H₀/c)", clims = (-9.5, -3.5), cbar = true, xvar = log10(M.g.a), xlims = (-3.4, 0.0))
pMcheb, pMcub, pMcubcheb, pMclass = plot_heatmap_errors(SM, τs, lingrid(1, 2000; length = 500), kgrid_cheb, kgrid_cub, kgrid_cubcheb, kgrid_class; ylabel = "k / (H₀/c)", clims = (-5.5,  0.5), cbar = true, xvar = log10(M.g.a), xlims = (-3.4, 0.0))
pLcheb, pLcub, pLcubcheb, pLclass = plot_heatmap_errors(SL, τs, lingrid(1, 2000; length = 500), kgrid_cheb, kgrid_cub, kgrid_cubcheb, kgrid_class; ylabel = "k / (H₀/c)", clims = (-8.5, -2.5), cbar = true, xvar = log10(M.g.a), xlims = (-3.4, 0.0))

# fake a colorbar strip with a gradient heatmap, since GR doesn't render colorbar=:top
function colorbar_strip(clims; n = 512, title = "", kw...)
    xs = range(clims[1], clims[2]; length = n) # log10(error) values, used for coloring
    xticks = 10.0 .^ (ceil(Int, clims[1]):floor(Int, clims[2])) # one tick per decade
    return heatmap(10.0 .^ xs, [0], reshape(xs, 1, n); clims, xscale = :log10, xticks, colorbar = false, yticks = nothing, ylabel = "", xlabel = "", title, framestyle = :box, xmirror = true, kw...)
end
p = plot(
    colorbar_strip(pTcheb[1][:clims]; title = "$STtitle", yticks = ([0], ["error"]), ytickfontsize = 12, top_margin = 3*Plots.mm),
    colorbar_strip(pEcheb[1][:clims]; title = "$SEtitle"),
    colorbar_strip(pMcheb[1][:clims]; title = "$SMtitle"),
    colorbar_strip(pLcheb[1][:clims]; title = "$SLtitle"),
    plot(pTcheb; xlabel = nothing, xticks = nothing, ylabel = "k / (H₀/c)", title = "", left_margin = 6*Plots.mm),
    plot(pEcheb; xlabel = nothing, xticks = nothing, yticks = nothing, ylabel = nothing, title = ""),
    plot(pMcheb; xlabel = nothing, xticks = nothing, yticks = nothing, ylabel = nothing, title = ""),
    plot(pLcheb; xlabel = nothing, xticks = nothing, ylabel = nothing, yticks = ([1000], ["Chebyshev"]), yrotation = -90, ymirror = true, ytickfontsize = 12, title = ""),
    plot(pTcub; xlabel = nothing, xticks = nothing, ylabel = "k / (H₀/c)", title = ""),
    plot(pEcub; xlabel = nothing, xticks = nothing, yticks = nothing, ylabel = nothing, title = ""),
    plot(pMcub; xlabel = nothing, xticks = nothing, yticks = nothing, ylabel = nothing, title = ""),
    plot(pLcub; xlabel = nothing, xticks = nothing, ylabel = nothing, yticks = ([1000], ["cubic (equispaced)"]), yrotation = -90, ymirror = true, ytickfontsize = 12, title = ""),
    plot(pTcubcheb; xlabel = nothing, xticks = nothing, ylabel = "k / (H₀/c)", title = ""),
    plot(pEcubcheb; xlabel = nothing, xticks = nothing, yticks = nothing, ylabel = nothing, title = ""),
    plot(pMcubcheb; xlabel = nothing, xticks = nothing, yticks = nothing, ylabel = nothing, title = ""),
    plot(pLcubcheb; xlabel = nothing, xticks = nothing, ylabel = nothing, yticks = ([1000], ["cubic (Chebyshev grid)"]), yrotation = -90, ymirror = true, ytickfontsize = 12, title = ""),
    plot(pTclass; ylabel = "k / (H₀/c)", title = ""),
    plot(pEclass; ylabel = nothing, yticks = nothing, title = "", bottom_margin = 5*Plots.mm),
    plot(pMclass; ylabel = nothing, yticks = nothing, title = ""),
    plot(pLclass; ylabel = nothing, yticks = ([1000], ["cubic (CLASS grid)"]), yrotation = -90, ymirror = true, ytickfontsize = 12, title = "");
    colorbar = false, layout = grid(5, 4; heights = [0.02, 0.245, 0.245, 0.245, 0.245]), size = (1400, 950), margin = -0.75*Plots.mm
)
savefig(p, "papers/paper2_chebyshev/figures/heaterr.pdf")
p

function plot_time_slice(S, τ, ks_raw, klengths; f = identity, tol = 1e-7, kinterpolate = :chebyshev, yerrlims = (1e-10, 1e0), kwargs...)
    Ss_raw = sources(S, [τ], ks_raw; tol)[1, :] # slice in time
    margin = 3*Plots.mm
    title = "$S, z(τ) = $(Int(round(sol(M.g.z, τ))))"
    p = plot(ks_raw, Ss_raw; title, label = "$(length(ks_raw)) solved k-modes", color = :black, linewidth = 4, size = (600, 500), layout = grid(2, 1, heights=[0.75, 0.25]), link = :x, margin)
    for (color, klength) in enumerate(klengths)
        label = "$klength points"
        if kinterpolate == :chebyshev
            kgrid = ChebyshevInterpolator(ks_raw[begin], ks_raw[end], klength - 1; f)
        elseif kinterpolate == :cubic
            kgrid = CubicSplineInterpolator(lingrid(ks_raw[begin], ks_raw[end]; length = klength); f, bc = CubicFit())
        elseif kinterpolate == :equispaced
            @assert f == identity
            kgrid = EquispacedInterpolator(ks_raw[begin], ks_raw[end], klength - 1)
        else
            throw(ArgumentError("Unknown k-interpolation method $kinterpolate"))
        end
        Ss = sources(S, [τ], ks_raw, kgrid; tol)[1, :] # slice in time
        plot!(p, ks_raw, Ss; color, label, xformatter = _ -> "", bottom_margin = -5*Plots.mm, top_margin = -1*Plots.mm, subplot = 1, kwargs...)
        plot!(p, ks_raw, abs.(Ss .- Ss_raw); color, xlabel = "k / (H₀/c)", ylabel = "error", yscale = :log10, label = nothing, ylims = yerrlims, yticks = 10.0 .^ (-8:2:8), subplot = 2)
    end
    return p
end
pcheb = plot_time_slice(1e-5*ST, τrec, lingrid(1, 2000; length = 500), 20:20:100; kinterpolate = :chebyshev, yerrlims = (1e-9, 1e0), ylims = (-1.3, 1.3), legend_position = :topright, title = "10⁻⁵⋅$STtitle") # at recombination (peak of visibility function)
pcub = plot_time_slice(1e-5*ST, τrec, lingrid(1, 2000; length = 500), [20:20:100; 200:100:400]; kinterpolate = :cubic, yerrlims = (1e-9, 1e0), ylims = (-1.3, 1.3), legend_position = :topright, legend_columns = 2, title = "10⁻⁵⋅$STtitle")
pequi = plot_time_slice(1e-5*ST, τrec, lingrid(1, 2000; length = 500), 20:20:60; kinterpolate = :equispaced, yerrlims = (1e-9, 1e0), ylims = (-1.3, 1.3), legend_position = :topright, title = "10⁻⁵⋅$STtitle")
savefig(pcheb, "papers/paper2_chebyshev/figures/reccheb.pdf")
savefig(pcub, "papers/paper2_chebyshev/figures/reccub.pdf")
savefig(pequi, "papers/paper2_chebyshev/figures/recequi.pdf")

# Chebyshev coefficients cₘ (up to sign) of the interpolant through values fs at the Chebyshev points of the 2nd kind, by a DCT-I
function chebcoeffs(fs)
    n = length(fs) - 1
    w(j) = j == 0 || j == n ? 1/2 : 1.0
    cs = [2/n * sum(w(j) * fs[j+1] * cospi(j*m/n) for j in 0:n) for m in 0:n]
    cs[begin] /= 2
    cs[end] /= 2
    return cs
end

# Plot decay of Chebyshev coefficients
function plot_chebyshev_coefficients(S, τ, kgrid; tols = 1e-7, kwargs...)
    p = plot(; yscale = :log10, xlabel = "m", ylabel = "|cₘ|", title = @sprintf("S(τ = %.3f, k) = %s", τ, S))
    for tol in tols
        Ss = sources(S, [τ], kgrid.xs; tol)[1, :] # values at the nodes
        ns = 0:order(kgrid)
        cs = abs.(chebcoeffs(Ss))
        plot!(p, ns, cs; label = @sprintf("ODE tolerance %.0e", tol), kwargs...)
    end
    return p
end
kgrid = ChebyshevInterpolator(1.0, 2000.0, 300 - 1)
pT = plot_chebyshev_coefficients(ST, τrec, kgrid; tols = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7], yticks = 10.0 .^ (-20:20), ylims = (1e-6, 1e5))
pE = plot_chebyshev_coefficients(SE, τrec, kgrid; tols = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7], yticks = 10.0 .^ (-20:20))
pM = plot_chebyshev_coefficients(SM, τ0, kgrid; tols = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7], yticks = 10.0 .^ (-20:20), ylims = (1e-6, 1e5))
pL = plot_chebyshev_coefficients(SL, τ0, kgrid; tols = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7], yticks = 10.0 .^ (-20:20))

# Merge to one figure
p = plot(
    plot(pT; title = "$STtitle, z(τ) = $(Int(round(sol(M.g.z, τrec))))", ylims = (1e-6, 1e5), ylabel = "|cₘ|", legend = nothing, left_margin = 7*Plots.mm),
    plot(pE; title = "$SEtitle, z(τ) = $(Int(round(sol(M.g.z, τrec))))", ylims = (1e-10, 1e1), ylabel = nothing, legend = nothing),
    plot(pM; title = "$SMtitle, z(τ) = $(Int(round(sol(M.g.z, τ0))))", ylims = (1e-7, 1e4), ylabel = nothing, legend = nothing),
    plot(pL; title = "$SLtitle, z(τ) = $(Int(round(sol(M.g.z, τ0))))", ylims = (1e-11, 1e0), ylabel = nothing);
    xlims = (0, 300), xticks = 0:50:500,
    size = (1400, 400), layout = (1, 4), top_margin = 3*Plots.mm, bottom_margin = 7*Plots.mm, link = :y,
)
savefig("papers/paper2_chebyshev/figures/coeffs.pdf")

# Solve perturbations for the wavenumbers kinterp, saving only at the line-of-sight integration times (like spectrum_cmb(prob))
solve_cmb(kinterp) = solve(prob, kinterp; ptsaveat = bgsol -> SymBoltz.default_tgrid(bgsol)[end])

# l-interpolation
ls = unique([2.0:1.0:50.0; 50.0:5.0:200.0; 200.0:10.0:3000.0]) # every 1/5/10-th l
for mode in [:TT, :EE, :ψψ]
    sol_cmb = solve_cmb(SymBoltz.default_kgrid(cmb = mode))
    jl = SphericalBesselCache(ls)
    Cls = spectrum_cmb(mode, sol_cmb, jl) # no interpolation

    jl_cub = SphericalBesselCache(CubicSplineInterpolator(joingrids!(lingrid(2, 10; length=8), lingrid(10, 100; length=9), lingrid(100, 3000; length=55)); bc = CubicFit()))
    jl_cheb = SphericalBesselCache(ChebyshevInterpolator(ls[begin], ls[end], 70 - 1))
    jl_piecewise = SphericalBesselCache(PiecewiseInterpolator(ChebyshevInterpolator(2, 10, 6 - 1), ChebyshevInterpolator(11, 3000, 64 - 1))) # Limber approximation off/on for l ≤ 10 / l ≥ 11
    jl_chebint = SphericalBesselCache(ChebyshevIntegerInterpolator(Int(ls[begin]), Int(ls[end]), 70 - 1))
    Cls_cub = spectrum_cmb(mode, sol_cmb, jl_cub, ls; linterp_normalization = l -> l^5)
    Cls_cheb = spectrum_cmb(mode, sol_cmb, jl_cheb, ls; linterp_normalization = l -> l^5)
    Cls_piecewise = spectrum_cmb(mode, sol_cmb, jl_piecewise, ls; linterp_normalization = l -> l^5)
    Cls_chebint = spectrum_cmb(mode, sol_cmb, jl_chebint, ls; linterp_normalization = l -> l^5)

    p = begin
        n = mode == :ψψ ? 2 : 1
        ylabel = "10⁹ " * Dict(:TT => "l (l+1) Cₗᵀᵀ", :EE => "l (l+1) Cₗᴱᴱ", :ψψ => "l²(l+1)² Cₗᴸᴸ")[mode]
        legend_position = Dict(:TT => :topleft, :EE => nothing, :ψψ => :bottomleft)[mode]
        curvelabel(s) = mode == :TT ? s : nothing # label curves only in the TT legend
        plot(; xscale = :log10, layout = grid(2, 1; heights = [0.75, 0.25]), size = (600, 500), link = :x, legend_position)
        if mode == :ψψ # mark Limber approximation for l ≥ 11 (in the background)
            vline!([11]; color = :gray, linestyle = :dash, label = "Limber approximation (l ≥ 11)", subplot = 1)
            vline!([11]; color = :gray, linestyle = :dash, label = nothing, subplot = 2)
        end
        plot!(ls, @. 1e9 * Cls * ls^n * (ls + 1)^n; color = :black, linewidth = 2, label = curvelabel("no interpolation"), ylabel, subplot = 1, xformatter = _ -> "")
        plot!(ls, @. 1e9 * Cls_cub * ls^n * (ls + 1)^n; color = 1, label = curvelabel("cubic spline"), subplot = 1)
        plot!(ls, @. 1e9 * Cls_cheb * ls^n * (ls + 1)^n; color = 2, label = curvelabel("Chebyshev"), subplot = 1)
        plot!(ls, @. 1e9 * Cls_piecewise * ls^n * (ls + 1)^n; color = 3, label = curvelabel("piecewise Chebyshev"), subplot = 1)
        plot!(ls, @. 1e9 * Cls_chebint * ls^n * (ls + 1)^n; color = 4, label = curvelabel("integer-rounded Chebyshev"), subplot = 1)
        plot!(ls, @. max(abs(Cls_cub / Cls - 1), 1e-99); color = 1, yscale = :log10, ylims = (1e-8, 1e0), label = nothing, ylabel = "rel. err.", subplot = 2, xlabel = "l", top_margin = -5*Plots.mm)
        plot!(ls, @. max(abs(Cls_cheb / Cls - 1), 1e-99); color = 2, label = nothing, subplot = 2)
        plot!(ls, @. max(abs(Cls_piecewise / Cls - 1), 1e-99); color = 3, label = nothing, subplot = 2)
        plot!(ls, @. max(abs(Cls_chebint / Cls - 1), 1e-99); color = 4, label = nothing, subplot = 2)
    end
    fname = Dict(:TT => "TT", :EE => "EE", :ψψ => "LL")[mode]
    savefig(p, "papers/paper2_chebyshev/figures/cmb$fname.pdf")
end

# TODO: show speedup factor for CMB TT computed with Chebyshev vs cubic splines in k+l
mode = :TT
normalization = :Dl
lmin, lmax = 2, 2500
ls = 50:lmax # evaluate errors at every ℓ ≥ 50
kmin, kmax = 0.01, 2000.0
xmax = 1.01 * kmax * τ0 # largest x = kχ in line-of-sight integrals; the same jₗ(x) grid everywhere makes its error cancel in comparisons

# Reference solution, computed directly at every ℓ (without ℓ-interpolation)
kinterp_ref = ChebyshevInterpolator(kmin, kmax, 1024 - 1)
Dl_ref = spectrum_cmb(mode, prob, SphericalBesselCache(ls; xmax); normalization, kinterp = kinterp_ref) # don't keep the ~0.6 GB jₗ cache

# 2D heatmap: C(ℓ) error as a function of (nk, nℓ), Chebyshev vs cubic splines
nks = 20:10:200 # TODO: 20:5:150
nls = 20:10:200

# Spectra for all (linterp, kinterp) combinations, as a matrix (l-grid, k-grid)
# Solve perturbations once per kinterp and keep the solutions (small with saveat),
# but build only one jₗ cache at a time (each takes up to ~50 MB with 200 l-points)
function spectra(linterps, kinterps)
    sols = [solve_cmb(kinterp) for kinterp in kinterps]
    Dls = [fill(NaN, length(ls)) for _ in linterps, _ in kinterps]
    for (i, linterp) in enumerate(linterps)
        isnothing(linterp) && continue
        jl = SphericalBesselCache(linterp; xmax)
        Dls[i, :] .= [spectrum_cmb(mode, sol, jl, ls; normalization) for sol in sols]
    end
    return Dls
end

linterps_cheb = [ChebyshevInterpolator(lmin, lmax, nl - 1) for nl in nls]
linterps_cub = [CubicSplineInterpolator(lingrid(lmin, lmax; length = nl); bc = CubicFit()) for nl in nls]
nlmax_chebint = 110 # integer-rounded Chebyshev nodes on [2, 2500] coincide from 113 points
linterps_chebint = [nl ≤ nlmax_chebint ? ChebyshevIntegerInterpolator(lmin, lmax, nl - 1) : nothing for nl in nls]
kinterps_cheb = [ChebyshevInterpolator(kmin, kmax, nk - 1) for nk in nks]
kinterps_cub = [CubicSplineInterpolator(lingrid(kmin, kmax; length = nk); bc = CubicFit()) for nk in nks]
linterps_cubnu = [CLASSCubicSplineMultipoleInterpolator(lmin, lmax, nl) for nl in nls]
kinterps_cubnu = [LogShiftedCubicSplineWavenumberInterpolator(kmin, kmax, nk) for nk in nks]
Dls_cheb = spectra(linterps_cheb, kinterps_cheb)
Dls_cub = spectra(linterps_cub, kinterps_cub)
Dls_cubnu = spectra(linterps_cubnu, kinterps_cubnu)
Dls_chebint = spectra(linterps_chebint, kinterps_cheb)

kedges = nks[begin:end-1] .+ diff(nks) ./ 2
ledges = nls[begin:end-1] .+ diff(nls) ./ 2

l2rel(Dl) = norm(Dl ./ Dl_ref .- 1) / sqrt(length(Dl)) # RMS relative error over ls

p_cheb = heatmap(nks, nls, log10.(l2rel.(Dls_cheb)); xlabel = "number of k-points", ylabel = "number of ℓ-points", title = "RMS of rel. err. of Cₗᵀᵀ (Chebyshev)", xticks = nks[begin:2:end], yticks = nls, colorbar = true, clims = (-6.5, 0.5))
vline!(p_cheb, kedges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)
hline!(p_cheb, ledges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)

p_cub = heatmap(nks, nls, log10.(l2rel.(Dls_cub)); xlabel = "number of k-points", ylabel = "number of ℓ-points", title = "RMS of rel. err. of Cₗᵀᵀ (cubic spline, uniform)", xticks = nks[begin:2:end], yticks = nls, colorbar = true, clims = (-6.5, 0.5))
vline!(p_cub, kedges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)
hline!(p_cub, ledges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)

p_cubnu = heatmap(nks, nls, log10.(l2rel.(Dls_cubnu)); xlabel = "number of k-points", ylabel = "number of ℓ-points", title = "RMS of rel. err. of Cₗᵀᵀ (cubic spline, nonuniform)", xticks = nks[begin:2:end], yticks = nls, colorbar = true, clims = (-6.5, 0.5))
vline!(p_cubnu, kedges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)
hline!(p_cubnu, ledges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)

p_chebint = heatmap(nks, nls, log10.(l2rel.(Dls_chebint)); xlabel = "number of k-points", ylabel = "number of ℓ-points", title = "RMS of rel. err. of Cₗᵀᵀ (integer Chebyshev)", xticks = nks[begin:2:end], yticks = nls, colorbar = true, clims = (-6.5, 0.5))
vline!(p_chebint, kedges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)
hline!(p_chebint, ledges; color = :black, alpha = 0.2, linewidth = 1, label = nothing)
annotate!(p_chebint, mean(extrema(nks)), (nlmax_chebint + maximum(nls) + step(nls)) / 2, text("inaccessible:\nrounded nodes coincide", 12, :center, :vcenter)) # center of the empty cells with nl > nlmax_chebint

function colorbar_strip(clims; n = 512, title = "", kw...)
    ys = range(clims[1], clims[2]; length = n) # log10(error) values, used for coloring
    yticks = 10.0 .^ (ceil(Int, clims[1]):floor(Int, clims[2])) # one tick per decade
    return heatmap([0], 10.0 .^ ys, reshape(ys, n, 1); clims, yscale = :log10, yticks, colorbar = false, xticks = nothing, xlabel = "", ylabel = "", title, framestyle = :box, ymirror = true, kw...)
end

p = plot(
    plot(p_cheb; left_margin = 8*Plots.mm),
    plot(p_chebint; ylabel = nothing, yticks = nothing),
    plot(p_cub; ylabel = nothing, yticks = nothing),
    plot(p_cubnu; ylabel = nothing, yticks = nothing),
    colorbar_strip(p_cheb[1][:clims]; left_margin = -2*Plots.mm);
    xrotation = 0, colorbar = nothing,
    size = (2200, 450), layout = grid(1, 5; widths = [0.2475, 0.2475, 0.2475, 0.2475, 0.01]), bottom_margin = 7*Plots.mm, top_margin = 3*Plots.mm,
)
savefig(p, "papers/paper2_chebyshev/figures/kl.pdf")

# Convergence of the reference spectrum: change in Cₗ when refining one precision parameter at a time
# Compute Cₗ directly at validation multipoles (no l-interpolation), with jₗ(x) only up to the largest x = kχ to save memory
ls_val = unique([2:50; 50:5:200; 200:10:lmax])
function Dl_val(; kmax = kmax, kinterp = ChebyshevInterpolator(kmin, kmax, 1024 - 1), dx = 2π/15, prob = prob, kwargs...)
    jl = SphericalBesselCache(ls_val; xmax = 1.01*kmax*τ0, dx)
    return spectrum_cmb(mode, prob, jl; normalization, kinterp, kwargs...)
end
M20 = ΛCDM(lmax = 20)
prob20 = CosmologyProblem(M20, parameters_Planck18(M20))
Dl_fid = Dl_val()
Dls_fine = [
    "Chebyshev k-points (1024 → 2048)" => Dl_val(kinterp = ChebyshevInterpolator(kmin, kmax, 2048 - 1)),
    "kₘₐₓ (2000 → 3000)" => Dl_val(kmax = 3000.0, kinterp = ChebyshevInterpolator(kmin, 3000.0, 1536 - 1)),
    "k-quadrature (Δk = π/2τ₀ → π/4τ₀)" => Dl_val(kquad = SymBoltz.default_kquad(kmin, kmax, τ0; Δk = π/4τ0)),
    "τ-quadrature (600 → 1200)" => Dl_val(τquad = SymBoltz.default_τquad(τi, τrec, τ0; N = 1200)),
    "jₗ(x) spacing (2π/15 → 2π/30)" => Dl_val(dx = π/15),
    "ODE tolerance (10⁻⁵ → 10⁻⁶)" => Dl_val(ptreltol = 1e-6, ptabstol = 1e-6),
    "hierarchy ℓₘₐₓ (10 → 20)" => Dl_val(prob = prob20),
]

p = plot(; xscale = :log10, yscale = :log10, xlabel = "ℓ", ylabel = "relative change in Cₗᵀᵀ", xlims = (2, lmax), xticks = [1, 10, 100, 1000], xminorticks = 9, xminorgrid = true, xformatter = l -> string(round(Int, l)),ylims = (1e-9, 1e-1), yticks = 10.0 .^ (-9:-1), size = (1400, 500), legend_position = :outertop, legend_columns = 3, left_margin = 7*Plots.mm, right_margin = 3*Plots.mm, bottom_margin = 7*Plots.mm) # 1400 px wide like the other full-width figures
vspan!(p, [2, 50]; color = :gray, alpha = 0.15, label = nothing) # excluded from the error in the (k, ℓ) figure
for (i, (label, Dl)) in enumerate(Dls_fine[2:end]) # non-interpolation settings: dashed, below
    plot!(p, ls_val, abs.(Dl ./ Dl_fid .- 1); label, color = i+1, linestyle = :dash, linewidth = 1.5)
end
plot!(p, ls_val, abs.(last(Dls_fine[1]) ./ Dl_fid .- 1); label = first(Dls_fine[1]), color = 1, linewidth = 3) # interpolation: thick, solid, on top
savefig(p, "papers/paper2_chebyshev/figures/refconv.pdf")
p

# Benchmark Chebyshev vs nonuniform cubic splines with the fewest (k, ℓ)-points (in steps of 10) that reach RMS errors 10⁻³ and 10⁻⁴ (Chebyshev saturates around 10⁻⁵)
# Time the spectrum at every ℓ as the median of warm runs, excluding the one-time jₗ cache setup
println(strip(Sys.cpu_info()[1].model), ", Julia ", VERSION, ", ", Threads.nthreads(), " threads")
benchmarks = [
    "Chebyshev" => (nl -> ChebyshevInterpolator(lmin, lmax, nl - 1), nk -> ChebyshevInterpolator(kmin, kmax, nk - 1), [(50, 40), (60, 50)]),
    "cubic spline (nonuniform)" => (nl -> CLASSCubicSplineMultipoleInterpolator(lmin, lmax, nl), nk -> LogShiftedCubicSplineWavenumberInterpolator(kmin, kmax, nk), [(80, 90), (140, 140)]),
]
for (name, (linterp, kinterp, nkls)) in benchmarks, (nk, nl) in nkls
    jl, kint = SphericalBesselCache(linterp(nl); xmax), kinterp(nk)
    Dl = spectrum_cmb(mode, prob, jl, lmin:lmax; normalization, kinterp = kint)[ls .- lmin .+ 1] # warm up, and keep ℓ ≥ 50 for errors
    t = median([@elapsed spectrum_cmb(mode, prob, jl, lmin:lmax; normalization, kinterp = kint) for _ in 1:5])
    @printf("%s with %d × %d points: RMS error %.1e, max error %.1e, time %.2f s\n", name, nk, nl, l2rel(Dl), maximum(abs.(Dl ./ Dl_ref .- 1)), t)
end
