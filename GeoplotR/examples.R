library("GeoplotR")
graphics.off()
data(cath, test, TTG)

pdf(file='/home/pvermees/Dropbox/GeoplotR/examples.pdf',
    onefile=TRUE,width=8,height=8)

par(mar=c(3,3,.5,.5),mgp=c(2,1,0),mfrow=c(2,2))

tas_groups <- TAS(Na2O = TTG[,"Na2O"],
                  K2O = TTG[,"K2O"],
                  SiO2 = TTG[,"SiO2"],
                  plutonic = TRUE)
legend('topleft',legend='(a)',bty='n',cex=1.5)
table(tas_groups)

norm <- CIPW(TTG)

op <- par(mar=c(0,0,0,0))
bark_groups <- AnAbOr(An = norm[,"An"],
                      Ab = norm[,"Ab"],
                      Or = norm[,"Or"])
legend('topleft',legend='(b)',bty='n',cex=1.5)
par(op)

TiZrY_groups <- TiZrY(Ti = wtpct2ppm(test[,"TiO2"]),
                      Zr = test[,"Zr"],
                      Y = test[,"Y"],
                      type = "QDA",
                      ternary = FALSE,
                      show.labels = TRUE)
legend('topleft',legend='(c)',bty='n',cex=1.5)

tree_groups <- cart(dat = test,
                    option = 3,
                    type = "matrix",
                    plot = TRUE)
legend('topleft',legend='(d)',bty='n',cex=1.5)

dev.off()

bow_fen <- AFM(A = cath[,"Na2O"] + cath[,"K2O"],
               F = cath[,"FeOT"],
               M = cath[,"MgO"],
               twostage = TRUE,
               ternary = FALSE,
               genetic = TRUE)
