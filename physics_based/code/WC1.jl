path = joinpath(test_path, "carbonate")
myrun = load(path;format="Agilent")
method = Gmethod(groups=Dict("WC1" => "WC1"),
                 standards=Set(["WC1"]))
fit = process!(myrun,method)

fs = 12

snum = 4
sweep = 13
samp = myrun[snum]

anchor = KJ.getAnchor("U-Pb","WC1")
x0 = anchor.x0
y0 = anchor.y0
y1 = anchor.y1

ymin = -0.1
L5, L8, U58 = KJ.UPb_helper()
tt = collect(220:10:5070)
TWx = @. 1/(exp(L8*tt)-1)
TWy = @. U58*(exp(L5*tt)-1)/(exp(L8*tt)-1)
a = atomic(samp,method,fit)
p1 = Plots.plot((a.P./a.D),(a.d./a.D),
                seriestype=:scatter,
                markercolor=:white,
                markerstrokecolor=:grey,
                grid=false,
                legend=false,
                tick_direction=:out,
                ylim=(ymin,1.05*y0),
                size=(400, 400),
                xlab=L"^{238}\mathrm{U}/^{206}\mathrm{P\,\!b}",
                ylab=L"^{207}\mathrm{P\,\!b}/^{206}\mathrm{P\,\!b}",
                margin=-1Plots.mm)
Plots.plot!([(a.P./a.D)[sweep]],[(a.d./a.D)[sweep]],
            seriestype=:scatter,
            markercolor=:black)
Plots.plot!(TWx,TWy,linecolor=:black,linewidth=2)
Plots.plot!([0,x0],[y0,y1],
            linecolor=:black)
tticks = [250,500,1000,2000,3000,4000]
xticks = @. 1/(exp(L8*tticks)-1)
yticks = @. U58*(exp(L5*tticks)-1)/(exp(L8*tticks)-1)
Plots.plot!(xticks,yticks,
            seriestype=:scatter,
            markercolor=:black)
xoffset = [3.25,0,2.5,2,2,2].*1.2
yoffset = [0.03,0.03,0.03,0.01,0,0].*1.2
tticks = [250,500,1000,2000,3000,4000]
for i in eachindex(tticks)
    lab = string(tticks[i])
    if i == 1
        lab = lab * " Ma"
    end
    Plots.annotate!(xticks[i]+xoffset[i],
                    yticks[i]+yoffset[i],
                    lab,
                    font(fs-1,"Computer Modern"))
end
Plots.annotate!(-1,y0,text(L"y_0",:right,fs+2),:black)
Plots.annotate!(-1,y1,text(L"y_1",:right,fs+2),:black)
Plots.annotate!(x0+3,ymin+0.03,text(L"x_0",:right,fs+2),:black)
Plots.plot!([0,x0],[y1,y1],linecolor=:black,linestyle=:dot)
Plots.plot!([x0,x0],[ymin,y1],linecolor=:black,linestyle=:dot)
xm, xM = xlims(p1)
ym, yM = ylims(p1)
Plots.annotate!(xm-(xM-xm)/8, 0.95*yM, text(L"a)", :right, fs+2), :black)

p2, offset = KJ.plot(samp,method;fit=fit,
                     transformation="log",
                     title="",
                     ylim=(1,15),
                     return_offset=true)
dat = KJ.swinData(samp)
Pm = dat[:,method.P.channel]
Dm = dat[:,method.D.channel]
dm = dat[:,method.d.channel]
Plots.plot!(p2,[dat[sweep,1],dat[sweep,1],dat[sweep,1]],
            [log(Pm[sweep]+offset),log(Dm[sweep]+offset),log(dm[sweep]+offset)],
            seriestype=:scatter,
            markercolor=:black,
            label="")
            xm, xM = xlims(p2)
yM, yM = ylims(p2)
Plots.annotate!(xm-(xM-xm)/8, 0.95*yM, text(L"b)", :right, fs+2), :black)

Plots.plot(p1, p2, layout=grid(1,2,widths=(0.4,0.6)),
           left_margin=3Plots.mm, right_margin=0Plots.mm,
           top_margin=0Plots.mm, bottom_margin=3Plots.mm, size=(800,350))
plot!(fontsize=fs)