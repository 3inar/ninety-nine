source("Parameters_PublicCompetition.R")
source("dep_nonid_pmf_fun.R") # for this function
source("js_estimator.r")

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

simulate_independent_identical <- function(th=theta_SOTA) {
  list(X=replicate(m, rbinom(1, n, th)/n), th_max=th)
}

simulate_independent_nonidentical <- function(theta_max=theta_SOTA, 
                                              theta_min=theta_SOTA - d) {
  theta_vec = runif(m, min=theta_min, max=theta_max)
  list(X=sapply(theta_vec, \(th) rbinom(1, n, th)/n), th_max=max(theta_vec))
}

simulate_nonindependent_identical <- function(th=theta_SOTA) {
  X = 1-dep_nonid_pmf(n, m, rho, rep=1, rep(th, m), theta_0 = theta_SOTA)$x_fail/n
  list(X=X, th_max=th)
}

simulate_nonindependent_nonidentical <- function(theta_max=theta_SOTA, 
                                                 theta_min=theta_SOTA - d) {
  theta_vec = runif(m, min=theta_min, max=theta_max)
  X = 1-dep_nonid_pmf(n, m, rho, rep=1, theta_vec, theta_0 = theta_SOTA)$x_fail/n
  list(X=X, th_max=max(theta_vec))
}

future::plan("multisession", workers=25)

estimator_battery <- function(generator) {
  gen <- generator()
  dt <- gen$X
  thmx <- gen$th_max
  shr <- shrink_estimator(dt)
  est <- shr["mx"]
  wt <- shr["wt"]
  c(
    shr=est,
    wt=wt,
    zero=max(js_estimator(dt,0)),
    mean=max(js_estimator(dt, mean(dt))),
    nclass=max(js_estimator(dt, 0.5)),
    obs=max(dt),
    th_max=thmx
  )
}

B <- 1000
sims <- replicate(B, estimator_battery(simulate_independent_identical))
save(sims, file="shrink_indep_identical.rda")

sims <- replicate(B, estimator_battery(simulate_independent_nonidentical))
save(sims, file="shrink_indep_nonidentical.rda")

sims <- replicate(B, estimator_battery(simulate_nonindependent_identical))
save(sims, file="shrink_nonindep_identical.rda")

sims <- replicate(B, estimator_battery(simulate_nonindependent_nonidentical))
save(sims, file="shrink_nonindep_nonidentical.rda")
system2("osascript", args=c("-e", "'display dialog \"dinner is ready\"'"), 
        stdout = F, stderr = F, wait = F)

