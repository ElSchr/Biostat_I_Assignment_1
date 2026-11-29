# Assignment 2 - Clinical prediction models, Fall 2026: student template
# You need base R and the epitools package (for the WCGS data). No other packages.
#
# PROVIDED   : auc(), roc_points(), auc_ci(), calib(), calib_plot(), nb_all()  - use them, read them, do not edit them
# YOU WRITE  : net_benefit(), boot_optimism(), cv_auc()  and the models in tasks 3 and 5b
# Look for "TODO". Interpretation matters more than code: every result needs a sentence about what it means.

library(epitools)
set.seed(2025)

# ---------------------------------------------------------------- data step
data(wcgs)
wcgs$dibpat0f <- factor(wcgs$dibpat0, levels = 0:1, labels = c("B", "A"))
wcgs$agegroup <- cut(wcgs$age0, breaks = c(39, 45, 55, 60), include.lowest = TRUE, right = FALSE)
wcgs$smoker   <- ifelse(wcgs$ncigs0 > 0, 1, 0)
wcgs$smokerf  <- factor(wcgs$smoker, levels = c(0, 1), labels = c("No", "Yes"))
wcgs$heightcm <- wcgs$height0 * 2.54
wcgs$weightkg <- wcgs$weight0 * 0.45359237
wcgs$bmi      <- wcgs$weightkg / (wcgs$heightcm / 100)^2
wcgs$cholmmol <- wcgs$chol0 / 39
wcgs$sbp10    <- wcgs$sbp0 / 10
wcgs$cholmmol <- ifelse(wcgs$cholmmol < 15, wcgs$cholmmol, NA)

d  <- wcgs[, c("id", "agegroup", "age0", "cholmmol", "sbp10", "bmi", "smokerf", "arcus0", "dibpat0f", "chd69")]
dc <- na.omit(d)          # complete-case analysis set
c(all = nrow(d), complete = nrow(dc))

# ================================================================ PROVIDED FUNCTIONS
# AUC from ranks (Mann-Whitney): the probability that a random case has a higher predicted risk than a random non-case
auc <- function(y, p) {
  r  <- rank(p)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Sensitivity and specificity at every observed risk threshold (predict "case" if risk >= threshold)
roc_points <- function(y, p) {
  th   <- sort(unique(p))
  sens <- sapply(th, function(t) mean(p[y == 1] >= t))
  spec <- sapply(th, function(t) mean(p[y == 0] <  t))
  data.frame(threshold = th, sens = sens, spec = spec, youden = sens + spec - 1)
}

# Percentile bootstrap interval for the apparent AUC (predictions held fixed)
auc_ci <- function(y, p, B = 1000) {
  n <- length(y)
  b <- replicate(B, { i <- sample(n, replace = TRUE); auc(y[i], p[i]) })
  quantile(b, c(0.025, 0.975))
}

# Calibration intercept (calibration-in-the-large, slope fixed at 1) and calibration slope
calib <- function(y, p) {
  lp    <- qlogis(p)
  slope <- glm(y ~ lp, family = binomial)
  citl  <- glm(y ~ offset(lp), family = binomial)
  list(intercept = coef(citl)[[1]], intercept_ci = confint.default(citl)[1, ],
       slope = coef(slope)[["lp"]], slope_ci = confint.default(slope)["lp", ])
}

calib_plot <- function(y, p, main = "Calibration plot", g = 10) {
  grp <- cut(p, quantile(p, seq(0, 1, length.out = g + 1)), include.lowest = TRUE)
  px  <- tapply(p, grp, mean); py <- tapply(y, grp, mean)
  lim <- c(0, max(px, py) * 1.1)
  plot(px, py, xlim = lim, ylim = lim, pch = 16, xlab = "Predicted risk", ylab = "Observed proportion", main = main)
  abline(0, 1, col = "red")
  lines(lowess(p, y, iter = 0), col = "blue")
  legend("topleft", c("Perfect calibration", "Smoothed observed", "Decile groups"),
         col = c("red", "blue", "black"), lty = c(1, 1, NA), pch = c(NA, NA, 16), bty = "n")
}

# Net benefit of the "treat all" strategy at threshold(s) pt
nb_all <- function(y, pt) { prev <- mean(y); prev - (1 - prev) * pt / (1 - pt) }

# ================================================================ FUNCTIONS YOU WRITE
# >>> STUDENT FUNCTIONS START

# Net benefit of using the model at risk threshold(s) pt:  NB = TP/n - FP/n * pt/(1 - pt)
# Return one value per threshold in pt.
net_benefit <- function(y, p, pt) {
  # TODO: for each threshold t in pt
  #   TP = number with p >= t and y == 1
  #   FP = number with p >= t and y == 0
  #   NB = TP/n - FP/n * t/(1 - t)
  stop("TODO: write net_benefit()")
}

# Optimism-corrected AUC by bootstrap. The WHOLE modelling step is repeated in every bootstrap sample.
boot_optimism <- function(formula, data, B = 200) {
  yname <- all.vars(formula)[1]
  fit   <- glm(formula, data = data, family = binomial)
  app   <- auc(data[[yname]], fitted(fit))       # apparent AUC (given)
  opt   <- numeric(B)
  for (b in seq_len(B)) {
    # TODO a) draw a bootstrap sample of the rows (with replacement)
    # TODO b) refit the model on the bootstrap sample
    # TODO c) AUC of that model on the bootstrap sample
    # TODO d) AUC of the same model on the ORIGINAL data (use predict(..., newdata = data, type = "response"))
    # TODO e) opt[b] <- (c) - (d)
  }
  list(apparent = app, optimism = mean(opt), corrected = app - mean(opt), optimism_b = opt)
}

# K-fold cross-validation with pooled out-of-fold predictions; return the AUC and the predictions
cv_auc <- function(formula, data, K = 10) {
  yname <- all.vars(formula)[1]
  # TODO 1) give every row a random fold number 1..K (hint: sample(rep(1:K, length.out = nrow(data))))
  # TODO 2) for each fold k: fit the model on the other folds, predict risk for the rows in fold k
  # TODO 3) store the predictions in one vector in the original row order
  # TODO 4) return list(auc = <AUC of the pooled predictions>, pred = <the predictions>)
  stop("TODO: write cv_auc()")
}
# <<< STUDENT FUNCTIONS END

pdf("my-figures.pdf", width = 7, height = 6)

# ---------------------------------------------------------------- 1. Table 1
# TODO: describe all variables, overall and by CHD (chd69). (Optional: the tableone package.)
library(tableone)

tab1 <- CreateTableOne(
  vars = c("age0", "agegroup", "cholmmol", "sbp10",
           "bmi", "smokerf", "arcus0", "dibpat0f"),
  strata = "chd69",
  data = dc,
  factorVars = c("agegroup", "smokerf", "arcus0", "dibpat0f"),
  test = FALSE
)
                      
# save extremely ugly table to the pdf file -> nicer format will be used in the report with latex
tab1_text <- capture.output(
  print(
    tab1,
    showAllLevels = TRUE,
    addOverall = TRUE,
    quote = FALSE,
    noSpaces = TRUE
  )
)

par(mar = c(0, 0, 2, 0))
plot.new()
text(
  x = 0.02,
  y = seq(0.95, 0.05, length.out = length(tab1_text)),
  labels = tab1_text,
  adj = c(0, 1),
  family = "mono",
  cex = 0.65
)
title("Table 1: Characteristics by CHD status")

# ---------------------------------------------------------------- 2. Overall risk
# TODO: a. outcome  b. known risk factors  c. number of persons  d. overall prevalence

# c. number of persons
n_total <- nrow(dc)
print(paste("Number of persons in the complete-case dataset:", n_total))

# d. overall prevalence of CHD
prevalence_chd <- mean(dc$chd69)
print(paste("Overall prevalence of CHD:", round(prevalence_chd, 3)))


# ---------------------------------------------------------------- 3. Model
# TODO: choose the model type and predictors, with reasons. Compare candidates, for example
#   continuous vs grouped age, an age x behaviour-type interaction, non-linear terms.
#   Use AIC() and anova(m1, m2, test = "Chisq").
# Define f_model (the formula), fit (the glm), and the predicted risk dc$risk for every person.
# >>> STUDENT MODEL START
f_model <- NULL     # TODO e.g. chd69 ~ ...
fit     <- NULL     # TODO glm(f_model, data = dc, family = binomial)
dc$risk <- NULL     # TODO fitted risks
# <<< STUDENT MODEL END
summary(dc$risk)

# ---------------------------------------------------------------- 4. Discrimination
# a. ROC curve and AUC with 95% CI
rp <- roc_points(dc$chd69, dc$risk)
plot(1 - rp$spec, rp$sens, type = "l", lwd = 2, col = "red", xlab = "1 - specificity", ylab = "Sensitivity", main = "ROC curve")
abline(0, 1, lty = 3)
auc_app <- auc(dc$chd69, dc$risk)
ci_app  <- auc_ci(dc$chd69, dc$risk)
c(AUC = auc_app, ci_app)

# b. Threshold that maximises sensitivity + specificity
best <- rp[which.max(rp$youden), ]
best
points(1 - best$spec, best$sens, pch = 16, col = "green", cex = 1.5)

# c. Optimism-corrected AUC, 200 bootstrap repetitions (your boot_optimism)
bo <- boot_optimism(f_model, dc, B = 200)
c(apparent = bo$apparent, optimism = bo$optimism, corrected = bo$corrected)
ci_adj <- ci_app - bo$optimism      # 95% CI: the apparent interval shifted by the mean optimism
ci_adj
# TODO: is there a difference between the apparent and the corrected AUC? Why (or why not)?

# d. 10-fold cross-validation (your cv_auc)
cv <- cv_auc(f_model, dc, K = 10)
c(apparent = auc_app, bootstrap_corrected = bo$corrected, cv10 = cv$auc)
# TODO: compare the three AUCs

# ---------------------------------------------------------------- 5. Calibration
# a. Calibration curve, intercept and slope
cal <- calib(dc$chd69, dc$risk)
cal
calib_plot(dc$chd69, dc$risk, main = "Calibration, development data")
# TODO: why are the intercept and the slope (almost) exactly 0 and 1 here? What would you need to see a real test?

# b. Model with age group only
# >>> STUDENT AGEMODEL START
f_age      <- NULL    # TODO chd69 ~ agegroup
m_age      <- NULL    # TODO glm(...)
dc$risk_age <- NULL   # TODO fitted risks
# <<< STUDENT AGEMODEL END
auc_age <- auc(dc$chd69, dc$risk_age)
c(full = auc_app, agegroup = auc_age)

# c. Compare the two AUCs: paired bootstrap of the difference (both models refitted in every sample)
diffs <- replicate(1000, {
  db <- dc[sample(nrow(dc), replace = TRUE), ]
  a1 <- auc(db$chd69, fitted(glm(f_model, data = db, family = binomial)))
  a2 <- auc(db$chd69, fitted(glm(f_age,   data = db, family = binomial)))
  a1 - a2
})
c(difference = auc_app - auc_age, quantile(diffs, c(0.025, 0.975)))
anova(m_age, fit, test = "Chisq")     # the models are nested: likelihood ratio test
# TODO: interpret

# d. Both ROC curves in one figure
rp_age <- roc_points(dc$chd69, dc$risk_age)
plot(1 - rp$spec, rp$sens, type = "l", lwd = 2, col = "red", xlab = "1 - specificity", ylab = "Sensitivity", main = "ROC curves")
lines(1 - rp_age$spec, rp_age$sens, lwd = 2, col = "blue"); abline(0, 1, lty = 3)
legend("bottomright", c(sprintf("Full model, AUC %.2f", auc_app), sprintf("Age group only, AUC %.2f", auc_age)), col = c("red", "blue"), lwd = 2, bty = "n")

# ---------------------------------------------------------------- 6. Decision curve analysis
pt <- seq(0.01, 0.35, by = 0.01)
nb <- data.frame(pt = pt,
                 model = net_benefit(dc$chd69, dc$risk, pt),
                 agegroup = net_benefit(dc$chd69, dc$risk_age, pt),
                 all = nb_all(dc$chd69, pt), none = 0)
dca_plot <- function(with_age = FALSE) {
  plot(nb$pt, nb$model, type = "l", lwd = 2, col = "red", ylim = c(-0.02, max(nb$model) * 1.05),
       xlab = "Risk threshold", ylab = "Net benefit", main = "Decision curve")
  lines(nb$pt, nb$all, col = "grey40", lwd = 2); abline(h = 0, lwd = 2)
  if (with_age) lines(nb$pt, nb$agegroup, col = "blue", lwd = 2)
  legend("topright", c("Full model", if (with_age) "Age group only", "Treat all", "Treat none"),
         col = c("red", if (with_age) "blue", "grey40", "black"), lwd = 2, bty = "n")
}
# a. Your model against treat-all and treat-none
dca_plot()
# b. TODO: at which thresholds is the model useful (above BOTH default strategies)? Print them:
nb$pt[nb$model > pmax(nb$all, 0)]
round(nb[round(nb$pt, 2) %in% c(0.05, 0.10, 0.20), ], 4)
# c. Add the age-group model and compare
dca_plot(with_age = TRUE)
# TODO: interpret. What does a 10% threshold mean in terms of false positives per true positive?

# ---------------------------------------------------------------- 7. Discussion
# TODO a. clinical relevance  b. what is needed for use in a clinic  c. next steps


dev.off()
