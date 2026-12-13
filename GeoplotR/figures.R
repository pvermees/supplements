library("GeoplotR")

data(cath,test)

tas_groups <- TAS(Na2O = cath[,"Na2O"],
                  K2O = cath[,"K2O"],
                  SiO2 = cath[,"SiO2"])
table(tas_groups)

TTG <- read.csv('/home/pvermees/Dropbox/GeoplotR/TTG.csv')
norm <- CIPW(TTG)
bark_groups <- AnAbOr(An = norm[,"An"],
                      Ab = norm[,"Ab"],
                      Or = norm[,"Or"])

TiZrY_groups <- TiZrY(Ti = wtpct2ppm(test[,"TiO2"]),
                      Zr = test[,"Zr"],
                      Y = test[,"Y"],
                      type = "QDA",
                      ternary = FALSE,
                      show.labels = TRUE)

tree_groups <- cart(dat = test,
                    option = 1,
                    type = "matrix",
                    plot = TRUE)

bow_fen <- AFM(A = cath[,"Na2O"] + cath[,"K2O"],
               F = cath[,"FeOT"],
               M = cath[,"MgO"],
               twostage = FALSE,
               ternary = FALSE,
               genetic = TRUE)

