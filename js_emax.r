source("js_estimator.r")
source("Parameters_PublicCompetition.R")
source("dep_nonid_pmf_fun.R")

emax <- function(data, reps=10000) {
  # order of params: 
  #   test set size, 
  #   number of classifiers, 
  #   correlation to boss
  #   classifier,
  #   accuracies of the classifiers, 
  #   accuracy of boss classifier 
  sims <- dep_nonid_pmf_parallel(n, m, rho, reps, data, theta_0 = theta_SOTA, progress=F)
  1 - mean(sims)/n
}

shrink_estimator <- function(data) {
  max_obs <- max(data)
  
  # find the wt for which expected max in dep_nonid distribution is closest to
  # observed max
  wt <- optimize(\(w) { abs(emax(js_estimator(data, w)) - max_obs)}, c(0, 1))$minimum
  max_shrink <- max(js_estimator(data, wt))
  c(mx=max_shrink, wt=wt)
}
