fs = 12
snum = 11

path = joinpath(test_path, "lines")
myrun = load(path;format="Agilent")
method = Gmethod(name="Lu-Hf",
                 groups=Dict("Hog" => "Hogsbo",
                             "BP" => "BP"),
                 P=Pairing(ion="Lu176",proxy="Lu175",channel="Lu175 -> 175"),
                 D=Pairing(ion="Hf176",proxy="Hf176",channel="Hf176 -> 258"),
                 d=Pairing(ion="Hf177",proxy="Hf178",channel="Hf178 -> 260"),
                 standards=Set(["Hog","BP"]),
                 ndown=0)
fit = KJ.process!(myrun,method)

p1 = KJ.plot(myrun[snum],method;
             transformation="log",
             title="",
             ylim=(-1,12),
             den="Hf176 -> 258")
xm, xM = xlims(p1)
ym, yM = ylims(p1)
Plots.annotate!(xm-(xM-xm)/10,yM, text(L"a)", :right, fs), :black)

p2 = internoplot(myrun[snum],method,fit;
                 markercolor=:white,ylim=[0,6],
                 title="")
xm, xM = xlims(p2)
ym, yM = ylims(p2)
Plots.annotate!(xm-(xM-xm)/10,yM, text(L"b)", :right, fs), :black)

a = KJ.ACruncher(myrun[snum],method,fit)
x0, _, y0, _, _ = internochron(myrun[snum],method,fit)
E = df2cov([a.Phat a.Dhat a.dhat])
covs = (vP=E[1,1],vD=E[2,2],vd=E[3,3],sPD=E[1,2],sPd=E[1,3],sDd=E[2,3])
Pf = getP(x0,y0;a...,covs...)
df = getd(x0,y0;a...,covs...)
Df = @. Pf/x0 + df/y0

p3 = Plots.scatter(a.Phat,a.Dhat;legend=false,markercolor=:white)
Plots.scatter!(Pf,Df;legend=false,markercolor=:black)
xm, xM = xlims(p3)
ym, yM = ylims(p3)
Plots.annotate!(xm-(xM-xm)/10,yM, text(L"c)", :right, fs), :black)
xlabel!(L"\hat{P}(t),\hat{P}''(t)")
ylabel!(L"\hat{D}(t),\hat{D}''(t)")

p4 = Plots.scatter(a.Dhat,a.dhat./1000;legend=false,markercolor=:white)
Plots.scatter!(Df,df./1000;legend=false,markercolor=:black)
xm, xM = xlims(p4)
ym, yM = ylims(p4)
Plots.annotate!(xm-(xM-xm)/10,yM, text(L"d)", :right, fs), :black)
xlabel!(L"\hat{D}(t),\hat{D}''(t)")
ylabel!(L"\hat{d}(t),\hat{d}''(t) (\,\times 1000)")

Plots.plot(p1,p2,p3,p4;layout=(2,2),margin=0*Plots.mm,
           left_margin=2*Plots.mm,bottom_margin=1*Plots.mm,size=(750,450))