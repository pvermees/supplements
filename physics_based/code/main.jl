using KJ, Plots, Measures, LaTeXStrings, Infiltrator, Statistics, LinearAlgebra

default(;fontfamily="Computer modern",label="")
scalefontsizes(1.0)

function add_panel_number!(p,label;yf=1.0)
    xm, xM = xlims(p)
    ym, yM = ylims(p)
    Plots.annotate!(xm-(xM-xm)/8, yf*yM, text(label, :right, fs), :black)
end

script_dir = @__DIR__
test_path = pkgdir(KJ, "test/data")

include("MDC.jl")
savefig(joinpath(script_dir, "..", "figures", "MDC.pdf"))

include("WC1.jl")
savefig(joinpath(script_dir, "..", "figures", "WC1.pdf"))

include("ReOs.jl")
savefig(joinpath(script_dir, "..", "figures", "ReOs.pdf"))

include("Neptune.jl")
savefig(joinpath(script_dir, "..", "figures", "Neptune.pdf"))

include("internochron.jl")
savefig(joinpath(script_dir, "..", "figures", "internochron.pdf"))