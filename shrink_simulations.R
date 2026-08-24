source("Parameters_PublicCompetition.R")
source("dep_nonid_pmf_fun.R") # for this function

# takes a vector of data and shrinks each pt according to the established scheme
shrink <- function(data, weight, shrink_point) {
  weight*data + (1-weight)*shrink_point
}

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
  wt <- optimize(\(w) { abs(emax(shrink(data, w, 0.5)) - max_obs)}, c(0.5, 1))$minimum
  max_shrink <- max(shrink(data, wt, 0.5))
  max_shrink
}

simulate_independent_identical <- function(th=theta_SOTA) {
  replicate(m, rbinom(1, n, th)/n)
}

simulate_independent_nonidentical <- function(theta_max=theta_SOTA, 
                                              theta_min=theta_SOTA - d) {
  theta_vec = runif(m, min=theta_min, max=theta_max)
  sapply(theta_vec, \(th) rbinom(1, n, th)/n)
}

simulate_nonindependent_identical <- function(th=theta_SOTA) {
  1-dep_nonid_pmf(n, m, rho, rep=1, rep(th, m), theta_0 = theta_SOTA)$x_fail/n
}

simulate_nonindependent_nonidentical <- function(theta_max=theta_SOTA, 
                                                 theta_min=theta_SOTA - d) {
  theta_vec = runif(m, min=theta_min, max=theta_max)
  1-dep_nonid_pmf(n, m, rho, rep=1, theta_vec, theta_0 = theta_SOTA)$x_fail/n
}

future::plan("multisession", workers=20)

sims <- replicate(1000, { 
                    dt <- simulate_independent_identical() 
                    c(shrink_estimator(dt), max(dt)) }
)
save(sims, file="shrink_indep_identical.rda")

sims <- replicate(1000, { 
                    dt <- simulate_independent_nonidentical() 
                    c(shrink_estimator(dt), max(dt)) }
)
save(sims, file="shrink_indep_nonidentical.rda")

sims <- replicate(1000, { 
                    dt <- simulate_nonindependent_identical()
                    c(shrink_estimator(dt), max(dt)) }
)
save(sims, file="shrink_nonindep_identical.rda")

sims <- replicate(1000, { 
                    dt <- simulate_nonindependent_nonidentical()
                    c(shrink_estimator(dt), max(dt)) }
)
save(sims, file="shrink_nonindep_nonidentical.rda")

system2("osascript", args=c("-e", "'display dialog \"dinner is ready\"'"), 
        stdout = F, stderr = F, wait = F)
