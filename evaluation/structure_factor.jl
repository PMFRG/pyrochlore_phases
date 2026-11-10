# Structure factor chi(q) of one data point at one temperature

using Pkg
Pkg.activate(".")

using JLD2, CairoMakie
using PMFRGEvaluation                 # also gives SpinFRGLattices, getFourier
using SpinFRGLattices.Pyrochlore

# ---------------- settings ----------------
file    = "data/pyro_theta=15.0_J=[0.25, 1.0, 0.3]_NLen=10_N=32.jld2"
NLen    = 10
channel = :y
T       = 0.2                         # flow value to show; the nearest saved step is used
plane   = (x, y) -> (x, x, y)         # (kx, ky, kz) as a function of the plot axes; here the (h,h,l) plane
extent  = 6π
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
Tvals, chi = load_flow(file, channel)

i = argmin(abs.(Tvals .- T))
chi_R = chi[i, 1] # static, real-space chi

# Fourier transform chi_R
lattice = LatticeInfo(getPyrochlore(NLen), Pyrochlore)
chi_q   = getFourier(chi_R, lattice)

# Evaluate on a grid in the chosen plane and plot
k      = range(-extent, extent, length = 200)
values = [chi_q(plane(x, y)...) for x in k, y in k]
n      = floor(Int, extent / (2π))
m      = -n:n                                   # tick index; one tick per 2π
ticks  = (2π .* m, [j == 0 ? "0" : "$(2j)π" for j in m])

fig = Figure(size = (650, 550))
ax = Axis(fig[1, 1]; aspect = 1, xticks = ticks, yticks = ticks,
          title = "χ_$channel(q) at T = $(round(Tvals[i]; sigdigits = 3)), NLen = $NLen")
hm = heatmap!(ax, k, k, values; colormap = :magma)
Colorbar(fig[1, 2], hm)
name = replace(basename(file), ".jld2" => "")
save("evaluation/$(name)_chi$(channel).png", fig)
println("saved $(name)_chi$(channel).png   (max chi in plane = $(maximum(values)))")