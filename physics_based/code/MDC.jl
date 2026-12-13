path = joinpath(test_path, "Rb-Sr")
myrun = load(path;format="Agilent")
method = Gmethod(name = "Rb-Sr",
                 groups = Dict("MDC" => "MDC"),
                 P = Pairing(ion="Rb87",proxy="Rb85",channel="Rb85 -> 85"),
                 D = Pairing(ion="Sr87",proxy="Sr87",channel="Sr87 -> 103"),
                 d = Pairing(ion="Sr86",proxy="Sr88",channel="Sr88 -> 104"),
                 standards=Set(["MDC"]))
snum = 2
fs = 12
fit = process!(myrun, method)

samp = myrun[snum]
pred = KJ.predict(samp,method,fit) # samp must be a standard

anchor = KJ.getAnchor("Rb-Sr","MDC")
x0 = anchor.x0
y0 = anchor.y0

dat = KJ.swinData(samp)
Pm = dat[:,method.P.channel]
Dm = dat[:,method.D.channel]
dm = dat[:,method.d.channel]

P = pred[:,"P"]
D = pred[:,"D"]
d = pred[:,"d"]

p1 = Plots.plot([Pm./1000],[Dm],
                seriestype=:scatter,
                markercolor=:white,
                markerstrokecolor=:grey,
                grid=false,
                left_margin=1Plots.mm)
Plots.plot!([P./1000],[D],
            seriestype=:scatter,
            markercolor=:black)
xlabel!(L"P_m(t) (\!\times\!1000 )")
ylabel!(L"D_m(t)")
xm, xM = xlims(p1)
ym, yM = ylims(p1)
Plots.annotate!(xm-(xM-xm)/8, yM, text(L"a)", :right, fs), :black)

p2 = Plots.plot([Dm],[dm./1000],
                seriestype=:scatter,
                markercolor=:white,
                markerstrokecolor=:grey,
                grid=false)
Plots.plot!([D],[d./1000],
            seriestype=:scatter,
            markercolor=:black)
xlabel!(L"D_m(t)")
ylabel!(L"d_m(t) (\!\times\!1000)")
xm, xM = xlims(p2)
ym, yM = ylims(p2)
Plots.annotate!(xm-(xM-xm)/8, yM, text(L"b)", :right, fs), :black)

p3 = KJ.plot(myrun[snum], method; 
             fit=fit, title="", 
             transformation="log", 
             ylim=(1,16))
xm, xM = xlims(p3)
ym, yM = ylims(p3)
Plots.annotate!(xm-(xM-xm)/8, yM, text(L"c)", :right, fs), :black)

a = atomic(samp,method,fit)
p4 = Plots.plot((a.P./a.D),(a.d./a.D),
                seriestype=:scatter,
                markercolor=:white,
                marker=:circle,
                markerstrokecolor=:grey,
                grid=false)
Plots.plot!([x0,0],[0,y0],
            linecolor=:black)
xlabel!(L"\hat{P}(t)/\hat{D}(t)")
ylabel!(L"\hat{d}(t)/\hat{D}(t)")
Plots.annotate!(x0,y0/10,text(L"x_0", :right, fs), :black)
Plots.annotate!(x0/10,y0,text(L"y_0", :right, fs), :black)
xm, xM = xlims(p4)
ym, yM = ylims(p4)
Plots.annotate!(xm-(xM-xm)/8, yM, text(L"d)", :right, fs), :black)

Plots.plot(p1, p2, p3, p4, layout=(2,2), margin=0Plots.mm, size=(700,450))
plot!(fontsize=12)
