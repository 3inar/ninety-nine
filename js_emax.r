source("js_estimator.r")
source("dep_nonid_pmf_fun.R")
source("Parameters_PublicCompetition.R")

emax <- function(data, nn, mm, reps=10000) {
  # order of params: 
  #   test set size, 
  #   number of classifiers, 
  #   correlation to boss
  #   classifier,
  #   accuracies of the classifiers, 
  #   accuracy of boss classifier 
  sims <- dep_nonid_pmf_parallel(nn, mm, rho, reps, data, theta_0 = theta_SOTA, progress=F)
  1 - mean(sims)/nn
}

emax_auc <- function(data, ntr, nfa, reps=10000) {
  m_len <- length(data)
  
  # Parallelize the 'reps' iterations using future_map_dbl
  max_aucs <- furrr::future_map_dbl(1:reps, \(x) {
    source("auc_functions.R")
    sim_aucs <- sample(data, m_len, replace=TRUE)
    max(sim_competition(sim_aucs, ntr, nfa))
  }, .options = furrr::furrr_options(seed = TRUE))
  
  mean(max_aucs)
}

js_shrink_estimator <- function(data, nn, mm) {
  max_obs <- max(data)
  
  # find the wt for which expected max in dep_nonid distribution is closest to
  # observed max
  wt <- optimize(\(w) { abs(emax(js_estimator(data, w), nn, mm) - max_obs)}, c(0, 1))$minimum
  max_shrink <- max(js_estimator(data, wt))
  c(mx=max_shrink, wt=wt)
}

js_shrink_estimator_auc <- function(data, ntr, nfa) {
  max_obs <- max(data)
  
  wt <- optimize(\(w) { 
    abs(emax_auc(js_estimator(data, w), ntr, nfa) - max_obs)}, c(0, 1))$minimum
  
  max_shrink <- max(js_estimator(data, wt))
  c(mx=max_shrink, wt=wt)
}
