path = joinpath(test_path, "FIN2")
myrun = load(path;format="FIN2")
mergedrun = blocks(myrun,3)
setSwin!(mergedrun,[(30,50)];seconds=true)
method = Gmethod(name="U-Pb",
                 groups=Dict("91500" => "91500",),
                 P=Pairing(ion="U238",channel="238U"),
                 D=Pairing(ion="Pb206",channel="206Pb"),
                 d=Pairing(ion="Pb207",channel="207Pb"),
                 standards=Set(["91500"]))
Calibration!(method;standards=Set(["91500"]))
fit = process!(mergedrun,method)
#p1 = KJ.plot(mergedrun[1],method;fit=fit,transformation="log",den="206Pb")

snum = 5

p1 = KJ.plot(mergedrun[snum],method;transformation="log",den="206Pb",
             ylim=(-1,20))
add_panel_number!(p1,L"a)";yf=1.05)

function error_ellipse95(avg; n::Int=200)
    x, sx, y, sy, rho = avg
    rho = clamp(rho, -1.0, 1.0)
    covxy = rho*sx*sy
    Sigma = [sx^2 covxy; covxy sy^2]
    vals, vecs = eigen(Symmetric(Sigma))
    scale = sqrt(5.991464547107979) # chi2 quantile for p=0.95 and 2 dof
    vals = max.(vals, 0.0)
    t = range(0, 2*pi; length=n)
    unit = hcat(cos.(t), sin.(t))'
    ellipse = [x; y] .+ vecs*Diagonal(scale*sqrt.(vals))*unit
    return ellipse[1,:], ellipse[2,:]
end

a = KJ.ACruncher(mergedrun[snum],method,fit)
avg = averat(mergedrun[snum],method,fit)
x, y = avg[1], avg[3]
E = cov([a.Phat a.Dhat a.dhat])
D = getD(x,y;a...,vP=E[1,1],vD=E[2,2],vd=E[3,3],sPD=E[1,2],sPd=E[1,3],sDd=E[2,3])
P = x .* D
d = y .* D
p2 = Plots.plot(P.-a.Phat, D.-a.Dhat, 
                seriestype=:scatter, 
                markercolor=:blue,
                markeralpha=0.5,
                label="",
                grid=false,
                xlab=L"\epsilon'_{P}",
                ylab=L"\epsilon'_{D}")
Plots.hline!([0], linestyle=:dash, linecolor=:black)
Plots.vline!([0], linestyle=:dash, linecolor=:black)
add_panel_number!(p2,L"b)";yf=1.05)

p3 = Plots.plot((a.Phat./a.Dhat),(a.dhat./a.Dhat),
                seriestype=:scatter,
                markercolor=:white,
                markerstrokecolor=:grey,
                grid=false,
                legend=false,
                xlab=L"^{238}\mathrm{U}/^{206}\mathrm{P\,\!b}",
                ylab=L"^{207}\mathrm{P\,\!b}/^{206}\mathrm{P\,\!b}",
                margin=1Plots.mm)
add_panel_number!(p3,L"c)")

ex, ey = error_ellipse95(avg)
E_TW = cov([a.Phat./a.Dhat a.dhat./a.Dhat])/length(a.Phat)
x_TW = mean(a.Phat./a.Dhat)
y_TW = mean(a.dhat./a.Dhat)
avg_TW = [x_TW, sqrt(E_TW[1,1]), y_TW, sqrt(E_TW[2,2]), E_TW[1,2]/sqrt(E_TW[1,1]*E_TW[2,2])]
ex_TW, ey_TW = error_ellipse95(avg_TW)
E_W = cov([a.dhat./a.Phat a.Dhat./a.Phat])/length(a.Phat)
x_W = mean(a.dhat./a.Phat)
y_W = mean(a.Dhat./a.Phat)
x_TW_from_W = 1/y_W
y_TW_from_W = x_W/y_W
J = [0 -1/y_W^2; 1/y_W -x_W/y_W^2]
E_TW_from_W = J * E_W * J'
avg_TW_from_W = [x_TW_from_W, sqrt(E_TW_from_W[1,1]), 
                 y_TW_from_W, sqrt(E_TW_from_W[2,2]), 
                 E_TW_from_W[1,2]/sqrt(E_TW_from_W[1,1]*E_TW_from_W[2,2])]
ex_W, ey_W = error_ellipse95(avg_TW_from_W)
p4 = Plots.plot(ex_W,ey_W,seriestype=:polygon,
                fillcolor=:yellow,fillalpha=0.5,label="",
                xlab=L"^{238}\mathrm{U}/^{206}\mathrm{P\,\!b}",
                ylab=L"^{207}\mathrm{P\,\!b}/^{206}\mathrm{P\,\!b}",
                margin=1Plots.mm)
Plots.plot!(p4, ex_TW, ey_TW, seriestype=:polygon, fillcolor=:green, fillalpha=0.5, label="")
Plots.plot!(p4, ex, ey, seriestype=:polygon, fillcolor=:blue, fillalpha=0.5, label="")
xm, xM = xlims(p4)
ym, yM = ylims(p4)
add_panel_number!(p4,L"d)")

Plots.plot!(p3, ex_W, ey_W, seriestype=:polygon, fillcolor=:yellow, label="")
Plots.plot!(p3, ex_TW, ey_TW, seriestype=:polygon, fillcolor=:green, label="")
Plots.plot!(p3, ex, ey, seriestype=:polygon, fillcolor=:blue, label="")
Plots.plot!(p3,Shape([xm,xM,xM,xm], [ym,ym,yM,yM]), lw=1, fillalpha=0, label="")

Plots.plot(p1,p2,p3,p4,layout=(2,2),size=(700,400))