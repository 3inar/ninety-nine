source("Parameters_PublicCompetition.R")
source("dep_nonid_pmf_fun.R") # for this function
source("js_emax.r")
source("emax.r")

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

future::plan("multisession", workers=28)

estimator_battery <- function(generator) {
  gen <- generator()
  dt <- gen$X
  thmx <- gen$th_max

  shr_js <- js_shrink_estimator(dt,n,m)
  est_js <- shr_js["mx"]
  wt_js <- shr_js["wt"]

  shr_h <- shrink_estimator(dt,n,m)
  est_h <- shr_h["mx"]
  wt_h <- shr_h["wt"]
  c(
    shr_js=est_js,
    wt_js=wt_js,
    shr_h=est_h,
    wt_h=wt_h,
    zero=max(js_estimator(dt,0)),
    mean=max(js_estimator(dt, mean(dt))),
    nclass=max(js_estimator(dt, 0.5)),
    obs=max(dt),
    th_max=thmx
  )
}

B <- 500
sims <- replicate(B, estimator_battery(simulate_independent_identical))
save(sims, file="shrink_indep_identical.rda")
print("1/4")

sims <- replicate(B, estimator_battery(simulate_independent_nonidentical))
save(sims, file="shrink_indep_nonidentical.rda")
print("2/4")

sims <- replicate(B, estimator_battery(simulate_nonindependent_identical))
save(sims, file="shrink_nonindep_identical.rda")
print("3/4")

sims <- replicate(B, estimator_battery(simulate_nonindependent_nonidentical))
save(sims, file="shrink_nonindep_nonidentical.rda")

system2("osascript", args=c("-e", "'display dialog \"dinner is ready\"'"), 
        stdout = F, stderr = F, wait = F)


