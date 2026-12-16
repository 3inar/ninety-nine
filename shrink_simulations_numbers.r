load(file="shrink_indep_identical.rda")
# > rowMeans(sims)
# shr_js.mx  wt_js.wt  shr_h.mx   wt_h.wt      zero      mean    nclass       obs 
# 0.9125038 0.7988075 0.9125653 0.9885258 0.9173142 0.9000177 0.9172701 0.9173480 
#    th_max 
# 0.9000000  > rowMeans(sims)

load(file="shrink_indep_nonidentical.rda")
# > rowMeans(sims)
# shr_js.mx  wt_js.wt  shr_h.mx   wt_h.wt      zero      mean    nclass       obs 
# 0.9083958 0.8525342 0.9086084 0.9896852 0.9127625 0.8874955 0.9126268 0.9128613 
#    th_max 
# 0.8999755 

load(file="shrink_nonindep_identical.rda")
# > rowMeans(sims)
# shr_js.mx  wt_js.wt  shr_h.mx   wt_h.wt      zero      mean    nclass       obs 
# 0.9077124 0.7287284 0.9079986 0.9859021 0.9138064 0.8999251 0.9137785 0.9138280 
#    th_max 
# 0.9000000 

load(file="shrink_nonindep_nonidentical.rda")
# > rowMeans(sims)
# shr_js.mx  wt_js.wt  shr_h.mx   wt_h.wt      zero      mean    nclass       obs 
# 0.9048236 0.8581069 0.9051757 0.9881222 0.9099544 0.8873246 0.9098385 0.9100393 
#    th_max 
# 0.8999736 

