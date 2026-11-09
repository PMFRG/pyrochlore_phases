# Finite-size scaling of one data point: xi/L along the flow for several NLen, crossing = critical T.

using Pkg
Pkg.activate(".")

using JLD2, CairoMakie
using PMFRGEvaluation                 # also gives SpinFRGLattices, StaticArrays, maxCorrelationLength, getFourier
using SpinFRGLattices.Pyrochlore

# ---------------- settings ----------------
file    = "pyro_theta=15.0_J=[0.25, 1.0, 0.3]_NLen=6_N=32.jld2"
nlens   = [6, 8, 10]                  # the file name is reused with NLen=6 -> NLen=8 etc.
channel = :y                          # susceptibility chi_x, chi_y or chi_z
Q       = SA[4.0, 0.0, 0.0] * π       # wave vector at which xi is measured
# ------------------------------------------

# data layout as used in pyro_J2.jl
struct save_struct{T}
    Chi_x::Array{T,2}; Chi_y::Array{T,2}; Chi_z::Array{T,2}
    Sigma_x::Array{T,2}; Sigma_y::Array{T,2}; Sigma_z::Array{T,2}
    f_int::Vector{T}
end

# load the data
function load_flow(path, channel)
    data  = load_object(path)
    Tvals = [data[n][2] for n in eachindex(data)]
    chi = [getproperty(data[n][1], Symbol(:Chi_, channel))[:,1] for n in eachindex(data)]

    return Tvals, chi
end

# get the correlation length xi normalized over the lattice size L
function get_chi_norm(chis, NLen, Q)
    lattice = LatticeInfo(getPyrochlore(NLen), Pyrochlore)
    xi = zeros(length(chis))
    Threads.@threads for i in eachindex(chis)
        xi[i] = maxCorrelationLength(Q, getFourier(chis[i], lattice), NLen) / NLen
    end
    return xi
end

# Find where to curves first cross
function find_crossing(x, y1, y2; tol = 1e-3)
    d = y1 .- y2
    last = 0
    for i in eachindex(d)
        abs(d[i]) <= tol * max(maximum(abs, y1), maximum(abs, y2)) && continue
        if last > 0 && sign(d[i]) != sign(d[last])
            for j in last+1:i
                if d[j-1] * d[j] <= 0 && d[j-1] != d[j]
                    t = d[j-1] / (d[j-1] - d[j])
                    return 10^((1 - t) * log10(x[j-1]) + t * log10(x[j])), (1 - t) * y1[j-1] + t * y1[j]
                end
            end
        end
        last = i
    end
    return nothing
end

# Load the data for each NLen
data = Dict{Int,Any}()
for n in nlens
    path = joinpath(@__DIR__, "..", "data", replace(file, r"NLen=\d+" => "NLen=$n"))
    isfile(path) || (println("missing: ", path); continue)
    Tvals, chis = load_flow(path, channel)
    data[n] = (Tvals = Tvals, xiL = get_chi_norm(chis, n, Q))
end
ns = sort(collect(keys(data)))
length(ns) >= 2 || error("need at least two NLen")

# Find the finite size scaling collapse by computing the crossing between curves of different NLen
lowest_T  = maximum(minimum(data[n].Tvals) for n in ns)   # the highest of the lowest temperatures
highest_T = minimum(maximum(data[n].Tvals) for n in ns)   # the lowest of the highest temperatures

function truncate_xi(tlow, thigh, data)
    n_low = -1
    n_high = -1
    for n in eachindex(data.Tvals)
        if(n_low == -1 && data.Tvals[n] <= tlow)
            n_low = n
        end
        if(n_high == -1 && data.Tvals[n] <= thigh)
            n_high = n
        end
    end
    return (Tvals = data.Tvals[n_high:n_low], xiL = data.xiL[n_high:n_low])
end

curves = Dict(n => truncate_xi(lowest_T, highest_T, data[n]) for n in ns)

# Find the crossing between sets of different NLen
crossings = []
for a in ns, b in ns
    a < b || continue
    crossing = find_crossing(curves[a].Tvals, curves[a].xiL, curves[b].xiL)
    isnothing(crossing) || push!(crossings, crossing)
end

# Average the crossings
if isempty(crossings)
    Tc  = NaN
    xiL = NaN
else
    Tc  = 10^(sum(log10(c[1]) for c in crossings) / length(crossings))
    xiL = sum(c[2] for c in crossings) / length(crossings)
end
println(isempty(crossings) ? "no crossing -> disordered" : "critical parameter = $Tc   (xi/L = $xiL)")

# Plot
name = replace(basename(file), r"_NLen=\d+" => "", ".jld2" => "")
pal = Makie.wong_colors()
zoom = (max(Tc / 4, lowest_T), min(4Tc, highest_T)) # zoom in around the scaling collapse

fig = Figure(size = (1200, 500))
Label(fig[0, 1:2], "$name,  χ_$channel at Q = $(round.(Q ./ π; digits = 3))π"; fontsize = 16, font = :bold)
ax1 = Axis(fig[1, 1]; xlabel = "log₁₀ T", ylabel = "ξ / L", title = "full flow")
ax2 = Axis(fig[1, 2]; xlabel = "log₁₀ T", ylabel = "ξ / L",
           title = isnan(Tc) ? "zoom: coldest common window" : "zoom around Tc")
for ax in (ax1, ax2)
    vspan!(ax, log10(lowest_T), log10(highest_T); color = (:gray, 0.12))
    for (k, n) in enumerate(ns)
        lines!(ax, log10.(data[n].Tvals), data[n].xiL; color = pal[k], label = "NLen = $n")
    end
    vlines!(ax, log10(Tc); color = :red, linestyle = :dot, linewidth = 2.5, label = "Tc = $(round(Tc; sigdigits = 3))")
end
shown = [y for n in ns for (p, y) in zip(data[n].Tvals, data[n].xiL) if zoom[1] <= p <= zoom[2]]
pad = 0.08 * (maximum(shown) - minimum(shown))
xlims!(ax2, log10.(zoom)...)
ylims!(ax2, minimum(shown) - pad, maximum(shown) + pad)
axislegend(ax1; position = :lb)
save(joinpath(@__DIR__, "$(name)_fss.png"), fig)