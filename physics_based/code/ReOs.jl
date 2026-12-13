path = joinpath(test_path, "Re-Os")
myrun = load(path;format="Agilent")
method = Gmethod(name="Re-Os",
                 groups=Dict("Nis3" => "NiS-3",
                             "Nist_massbias" => "NIST610",
                             "Nist_REEint" => "NIST610",
                             "Qmoly" => "QMolyHill"),
                 P=Pairing(ion="Re187",proxy="Re185",channel="Re185 -> 185"),
                 D=Pairing(ion="Os187",channel="Os187 -> 251"),
                 d=Pairing(ion="Os188",proxy="Os189",channel="Os189 -> 253"),
                 standards=Set(["Qmoly"]))
Calibration!(method;standards=Set(["Nis3"]))
Re_bias = Calibration(num=(ion="Re187",channel="Os187 -> 251"),
                      den=(ion="Re185",channel="Re185 -> 249"),
                      standards=Set(["Nist_massbias"]))
method.P.interferences["Tm169 -> 185"] = MonoInterference(metal="Lu175 -> 191",
                                                          oxide="Ir191 -> 191",
                                                          standards=Set(["Nist_REEint"]))
method.D.interferences["Re187"] = Interference(proxy="Re185",
                                               channel="Re185 -> 249",
                                               bias=Re_bias)

fit = process!(myrun, method)
p1 = KJ.plot(myrun[3],method;
             channels=["Re185 -> 249","Os187 -> 251"],
             fit=fit,
             transformation="log",
             ylim=(1,9),
             title="Nist_massbias - 01")
add_panel_number!(p1,L"a)";yf=1.05)
p2 = KJ.plot(myrun[5],method;
             channels=["Lu175 -> 191","Ir191 -> 191"],
             fit=fit,
             transformation="log",
             ylim=(2,16),
             title="Nist_REEint - 01")
add_panel_number!(p2,L"b)";yf=1.05)
p3 = KJ.plot(myrun[1],method;
             channels=["Os187 -> 251","Os189 -> 253"],
             fit=fit,
             transformation="log",
             ylim=(1,12),
             title="NiS-3 - 01")
add_panel_number!(p3,L"c)";yf=1.05)
p4 = KJ.plot(myrun[7],method;
             channels=["Re185 -> 185","Os187 -> 251","Os189 -> 253"],
             fit=fit,
             transformation="log",
             ylim=(1,14),
             title="QMolyHill - 01")
add_panel_number!(p4,L"d)";yf=1.05)

Plots.plot(p1,p2,p3,p4,layout=(2,2),size=(700,400))