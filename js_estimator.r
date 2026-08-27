js_estimator <- function(theta_vec, theta_zero_vec) {
  th_diff <- theta_vec - theta_zero_vec
  m <- length(theta_vec)
  sig <- var(theta_vec)

  wt <- 1 - ((m - 2)*sig)/(norm(th_diff, type="2")^2)
  wt <- ifelse(wt < 0, 0, wt)

  # same as eq 10 in paper but rearranged 
  wt*theta_vec + (1 - wt)*theta_zero_vec
}

