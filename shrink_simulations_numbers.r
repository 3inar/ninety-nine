load(file="shrink_indep_identical.rda")
# > rowMeans(sims)
#    shr.mx     wt.wt      zero      mean    nclass       obs    th_max 
# 0.9127112 0.7979544 0.9174027 0.9000194 0.9173585 0.9174367 0.9000000 

load(file="shrink_indep_nonidentical.rda")
#> rowMeans(sims)
#   shr.mx     wt.wt      zero      mean    nclass       obs    th_max 
#0.9085284 0.8487210 0.9128573 0.8875281 0.9127218 0.9129560 0.8999744 

load(file="shrink_nonindep_identical.rda")
# > rowMeans(sims)
#    shr.mx     wt.wt      zero      mean    nclass       obs    th_max 
# 0.9080357 0.7171893 0.9138491 0.8998726 0.9138211 0.9138707 0.9000000 

load(file="shrink_nonindep_nonidentical.rda")> rowMeans(sims)
# > rowMeans(sims)
#    shr.mx     wt.wt      zero      mean    nclass       obs    th_max 
# 0.9045143 0.8592844 0.9098393 0.8874386 0.9097239 0.9099240 0.8999743 

