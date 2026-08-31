source("js_estimator.r")
source("js_emax.r")

# --- Data Loading ---
# Obesity
obesity_data <- readRDS("Obesity_kaggle_leadboard_data.RDS")$prv_score

# Cassava
cassava_data <- readRDS("Casava_kaggle_leadboard_data.RDS")$prv_score

# Melanoma (AUC)
load("melanoma_private.rda")
melanoma_data <- melanoma_scores

datasets <- list(
  Obesity = obesity_data,
  Cassava = cassava_data,
  Melanoma = melanoma_data
)

future::plan("multisession", workers=25)

for (name in names(datasets)) {
  theta_vec <- datasets[[name]]
  m <- length(theta_vec)
  
  res_zero <- js_estimator(theta_vec, 0)
  res_mean <- js_estimator(theta_vec, mean(theta_vec))
  res_shrink <- shrink_estimator(theta_vec)
  
  cat(sprintf("\n--- Dataset: %s ---\n", name))
  cat(sprintf("Original: Mean=%.4f, Var=%.4f, Max=%.4f\n", 
              mean(theta_vec), var(theta_vec), max(theta_vec)))
  cat(sprintf("Shrink to Zero: Mean=%.4f, Var=%.4f, Max=%.4f\n", 
              mean(res_zero), var(res_zero), max(res_zero)))
  cat(sprintf("Shrink to Mean: Mean=%.4f, Var=%.4f, Max=%.4f\n", 
              mean(res_mean), var(res_mean), max(res_mean)))
  cat(sprintf("Shrink (EMAX): Max=%.4f, wt=%.4f\n", 
              res_shrink["mx"], res_shrink["wt"]))
}
