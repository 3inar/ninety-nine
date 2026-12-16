source("plotting_params.R")
source("auc_functions.R")
source("Parameters_PublicCompetition.R")
source("js_estimator.r")

load("exp_auc_09491.rda")
load("melanoma_private.rda")

num_classifiers <- 1000
test_size <- 3000
ntr <- floor(test_size*malignant_rate)
nfa <- test_size - ntr

# file mxx loaded with the file exp_auc... contains sample maxima from a
# situation engineerd to have mean .949
max_mean <- mean(mxx)
# [1] 0.9490963
ci_max <- quantile(mxx, prob=c(.05/2, 1- .05/2))
#      2.5%     97.5% 
# 0.9409052 0.9599991

ci_single <- auc_ci(max(melanoma_scores), conf_level=.95, true_size=ntr,
                    false_size=nfa, n_sim=10000)

#truncated <- weight*melanoma_scores + (1-weight)*0.5
truncated <- js_estimator(melanoma_scores, 0.7172)

sims <- replicate(1000, max(sim_competition(sample(truncated, replace=T), ntr, nfa)))

ci_max <- quantile(sims, p=c(0.025, .975))


set.seed(2024-05-15)
boots <- sample(truncated, length(truncated), replace=T)
realization <- sim_competition(boots, ntr, nfa)


breaks <- hist(melanoma_scores, nclass=200)$breaks
xl=c(.6, 1)
yl=c(-1,40)

# new_png("auc_truncated_boot.png", n_figures=2)
# hist(melanoma_scores, nclass=200, prob=T, xlab="AUC",
#      xlim=xl, ylim=yl, col=colors, border=colors, main=NULL)
# #abline(v=threshold, col="green", lty="dashed")
# lines(ci_single, rep(yl[1], 2), col="red", lwd=2)
# abline(v=max(melanoma_scores), col="red", lty="dashed")
# dev.off()
# 
#yl=c(-0.25, 8.75)

# matches the other histograms
transgrey <- rgb(.6,.6,.6,.4)
darkgrey <- "gray20"

new_png("auc_shrink_boot.png", n_figures=2)
hist(melanoma_scores, nclass=200, prob=T, xlab="AUC",
     xlim=xl, ylim=yl, col=transgrey, border=transgrey, main=NULL)
hist(truncated, nclass=200, prob=T, xlab="AUC",
     xlim=xl, ylim=yl, col=darkgrey, border=darkgrey, main=NULL, add=T)
#abline(v=threshold, col="green", lty="dashed")
lines(ci_single, rep(yl[1], 2), col="red", lwd=2)
abline(v=max(melanoma_scores), col="red", lty="dashed")
dev.off()

max(truncated)
# [1] 0.8992448
sum(melanoma_scores > max(truncated))
# [1] 2013

new_png("auc_truncated_simulation.png", n_figures=2)
hist(melanoma_scores, nclass=200, prob=T, 
     xlab=latex2exp::TeX(r'(\widehat{AUC})'), xlim=xl, ylim=yl,
     col=transgrey, border=transgrey, main=NULL)
hist(realization, nclass=200, prob=T, 
     col=darkgrey, border=darkgrey, add=T)
lines(ci_max, rep(yl[1], 2), col="red", lwd=2)
abline(v=mean(mxx), col="red", lty="dashed")
dev.off()

# kajsa figures go to .96
