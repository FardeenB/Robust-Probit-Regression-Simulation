###############################################################################
# Prediction with the probit model: maximum likelihood vs robust (Mallows-type)
# M-estimator (Cantoni & Ronchetti, 2001), implemented in robustbase::glmrob().
#
# Experiments
#   E1  Clean probit model: cost of robustness for different sample sizes
#   E2  Outliers in the training data (Tukey-Huber contamination)
#   E3  Misspecified latent error distribution (logistic and heavy tails)
#
# Output (in folder `out_dir`):
#   results_raw.rds            all replications in long format
#   table1_E1.csv              E1: mean metrics by n and estimator
#   table2_E2.csv              E2: eps = 0.05, clean test set (A) vs contaminated (B)
#   table3_E3.csv              E3: excess risk and log-loss by error distribution
#   diff_*.csv                 paired differences (estimator - MLE) with MC s.e.
#   figure1_E2.pdf             E2: excess risk vs contamination level
#   figure2_E3.pdf             E3: excess risk by error distribution
###############################################################################

## ---- 0. Packages and settings --------------------------------------------
library(robustbase)   # glmrob()
library(mvtnorm)      # rmvnorm()
library(ggplot2)      # figures
library(parallel)     # mclapply() / parLapply()

QUICK     <- FALSE    # TRUE: small number of replications to test the code
n_cores   <- max(1, detectCores() - 1)
base_seed <- 2026
out_dir   <- "output"
dir.create(out_dir, showWarnings = FALSE)

R_E1 <- if (QUICK) 20 else 1000
R_E2 <- if (QUICK) 20 else 500
R_E3 <- if (QUICK) 20 else 500
n_test <- 20000       # size of the (fixed) test sets

## ---- 1. Data-generating process -------------------------------------------
p     <- 3
Sigma <- 0.5^abs(outer(1:p, 1:p, "-"))   # cov(x_j, x_k) = 0.5^|j-k|
beta  <- c(0, 1, 0.5, 0.25)              # (intercept, slopes)

# Latent error distributions. Each is rescaled such that its 75% quantile
# equals that of N(0,1): the bulk of the distribution is the same, only the
# tails differ. r() draws errors, cdf() gives P(e <= z) = link function.
q75 <- qnorm(0.75)
make_err <- function(rfun, pfun, qfun) {
  s <- q75 / qfun(0.75)
  list(r = function(n) s * rfun(n), cdf = function(z) pfun(z / s))
}
errors <- list(
  Normal   = make_err(rnorm, pnorm, qnorm),
  Logistic = make_err(rlogis, plogis, qlogis),
  t5       = make_err(function(n) rt(n, 5), function(z) pt(z, 5), function(q) qt(q, 5)),
  t3       = make_err(function(n) rt(n, 3), function(z) pt(z, 3), function(q) qt(q, 3)),
  Cauchy   = make_err(function(n) rt(n, 1), function(z) pt(z, 1), function(q) qt(q, 1))
)

# Clean data from the latent-index model y = 1{x'beta + e > 0}.
# `u` is a uniform draw per observation, used to select outliers; drawing it
# here gives common random numbers across contamination types and levels.
gen_clean <- function(n, err = errors$Normal) {
  x  <- rmvnorm(n, sigma = Sigma)
  lp <- drop(cbind(1, x) %*% beta)
  y  <- as.integer(lp + err$r(n) > 0)
  list(x = x, y = y, p_true = err$cdf(lp), u = runif(n), u2 = runif(n),
       out = rep(FALSE, n))
}

# Tukey-Huber contamination (1 - eps) F + eps G of a clean data set.
#   badlev_mod : bad leverage point x = (-2,-2,-2) with y = 1
#   badlev_far : bad leverage point x = (-4,-4,-4) with y = 1
#   flip       : label noise, y replaced by 1 - y
#   goodlev    : good leverage point x = (-4,-4,-4), y drawn from the model
contaminate <- function(d, type, eps) {
  if (eps == 0) return(d)
  out <- d$u < eps
  k   <- sum(out)
  if (k == 0) return(d)
  if (type %in% c("badlev_mod", "badlev_far", "goodlev")) {
    pos <- if (type == "badlev_mod") -2 else -4
    d$x[out, ] <- pos
    lp_out <- beta[1] + pos * sum(beta[-1])
    d$y[out] <- if (type == "goodlev") as.integer(d$u2[out] < pnorm(lp_out)) else 1L
  } else if (type == "flip") {
    d$y[out] <- 1L - d$y[out]
  } else stop("unknown contamination type")
  d$p_true[out] <- NA   # outliers do not follow the model F
  d$out <- out
  d
}

## ---- 2. Estimators ----------------------------------------------------------
# Every estimator returns a coefficient vector; predictions are F(x'b) with
# F = pnorm (probit) or plogis (logit). Failures return NA.
probit <- binomial(link = "probit")
logit  <- binomial(link = "logit")

safe_coef <- function(expr) {
  b <- tryCatch(suppressWarnings(coef(expr)), error = function(e) rep(NA_real_, p + 1))
  if (length(b) != p + 1 || any(!is.finite(b))) rep(NA_real_, p + 1) else unname(b)
}

estimators <- list(
  MLE      = list(link = pnorm,  fit = function(d) safe_coef(glm(y ~ x, family = probit, data = d))),
  Rob_none = list(link = pnorm,  fit = function(d) safe_coef(glmrob(y ~ x, family = probit, data = d, weights.on.x = "none"))),
  Rob_hat  = list(link = pnorm,  fit = function(d) safe_coef(glmrob(y ~ x, family = probit, data = d, weights.on.x = "hat"))),
  Rob_MCD  = list(link = pnorm,  fit = function(d) safe_coef(glmrob(y ~ x, family = probit, data = d, weights.on.x = "covMcd"))),
  Logit    = list(link = plogis, fit = function(d) safe_coef(glm(y ~ x, family = logit, data = d)))
)
est_main <- c("MLE", "Rob_none", "Rob_hat", "Rob_MCD")   # E1 and E2
est_E3   <- c(est_main, "Logit")                         # E3 adds the logit MLE

fit_all <- function(d, which) {
  df <- list(y = d$y, x = d$x)
  sapply(which, function(e) estimators[[e]]$fit(df))      # (p+1) x estimators
}

## ---- 3. Prediction metrics -------------------------------------------------
auc <- function(ph, y) {                                  # Mann-Whitney AUC
  r <- rank(ph); n1 <- sum(y == 1); n0 <- length(y) - n1
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
metrics <- function(ph, y, p_true = NULL) {
  pc <- pmin(pmax(ph, 1e-10), 1 - 1e-10)                  # clip for log-loss
  m <- c(Brier   = mean((ph - y)^2),
         LogLoss = -mean(y * log(pc) + (1 - y) * log(1 - pc)),
         MCR     = mean((ph > 0.5) != y),
         AUC     = auc(ph, y))
  if (!is.null(p_true)) m <- c(ExcessRisk = mean((ph - p_true)^2), m)
  m
}

# Evaluate all fitted estimators on one test set -> long data frame
evaluate <- function(B, test, test_label, use_p_true = TRUE, split_outliers = FALSE) {
  X1 <- cbind(1, test$x)
  rows <- list()
  for (e in colnames(B)) {
    b <- B[, e]
    if (anyNA(b)) next
    ph <- estimators[[e]]$link(drop(X1 %*% b))
    m  <- metrics(ph, test$y, if (use_p_true) test$p_true else NULL)
    rows[[length(rows) + 1]] <- data.frame(estimator = e, test = test_label, subset = "all",
                                           metric = names(m), value = unname(m))
    if (split_outliers && any(test$out)) {
      for (s in c("regular", "outlying")) {
        idx <- if (s == "regular") !test$out else test$out
        ms <- c(Brier = mean((ph[idx] - test$y[idx])^2), MCR = mean((ph[idx] > 0.5) != test$y[idx]))
        rows[[length(rows) + 1]] <- data.frame(estimator = e, test = test_label, subset = s,
                                               metric = names(ms), value = unname(ms))
      }
    }
  }
  do.call(rbind, rows)
}

# Coefficient estimates (for interpretation) -> long data frame.
# In E3 beta is only identified up to scale, so we also store the cosine
# similarity between the estimated and the true slope vector (direction).
coef_rows <- function(B) {
  out <- list()
  for (e in colnames(B)) {
    b <- B[, e]
    cosb <- sum(b[-1] * beta[-1]) / sqrt(sum(b[-1]^2) * sum(beta[-1]^2))
    out[[e]] <- data.frame(estimator = e, test = "coef", subset = "all",
                           metric = c(paste0("b", 0:p), "cos_slopes", "failed"),
                           value = c(b, cosb, as.numeric(anyNA(b))))
  }
  do.call(rbind, out)
}

## ---- 4. Parallel helper -----------------------------------------------------
# Each replication sets its own seed, so results do not depend on the number
# of cores or on the operating system.
par_lapply <- function(X, FUN) {
  if (n_cores == 1) return(lapply(X, FUN))
  if (.Platform$OS.type == "windows") {
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl))
    clusterEvalQ(cl, { library(robustbase); library(mvtnorm) })
    clusterExport(cl, ls(globalenv()), envir = globalenv())
    parLapply(cl, X, FUN)
  } else {
    mclapply(X, FUN, mc.cores = n_cores)
  }
}

## ---- 5. Fixed test sets -------------------------------------------------------
set.seed(base_seed)
test_A_normal <- gen_clean(n_test, errors$Normal)          # clean test set (E1, E2)

contam_types <- c("badlev_mod", "badlev_far", "flip", "goodlev")
eps_grid     <- c(0.01, 0.025, 0.05, 0.10)
grid_E2      <- expand.grid(type = contam_types, eps = eps_grid, stringsAsFactors = FALSE)

set.seed(base_seed + 1)
test_B_base <- gen_clean(n_test, errors$Normal)            # contaminated test sets (E2)
test_B <- lapply(seq_len(nrow(grid_E2)), function(k)
  contaminate(test_B_base, grid_E2$type[k], grid_E2$eps[k]))

set.seed(base_seed + 2)
test_E3 <- lapply(errors, function(err) gen_clean(n_test, err))  # one per error distribution

## ---- 6. Experiment 1: clean probit, different sample sizes ------------------
n_E1 <- c(100, 200, 500, 1000)

run_E1 <- function(r) {
  out <- list()
  for (n in n_E1) {
    set.seed(base_seed + 1e5 + r)             # same seed for every n
    tr <- gen_clean(n)
    B  <- fit_all(tr, est_main)
    res <- rbind(evaluate(B, test_A_normal, "A_clean"), coef_rows(B))
    out[[as.character(n)]] <- cbind(exp = "E1", rep = r, n = n, errors = "Normal",
                                    type = "none", eps = 0, res)
  }
  do.call(rbind, out)
}

## ---- 7. Experiment 2: outliers in the training data ---------------------------
n_E2 <- 500

run_E2 <- function(r) {
  set.seed(base_seed + 2e5 + r)
  tr0 <- gen_clean(n_E2)                      # common clean sample for all cells
  out <- list()
  B0 <- fit_all(tr0, est_main)                # eps = 0 baseline
  out[["clean"]] <- cbind(exp = "E2", rep = r, n = n_E2, errors = "Normal", type = "none",
                          eps = 0, rbind(evaluate(B0, test_A_normal, "A_clean"), coef_rows(B0)))
  for (k in seq_len(nrow(grid_E2))) {
    tr <- contaminate(tr0, grid_E2$type[k], grid_E2$eps[k])
    B  <- fit_all(tr, est_main)
    res <- rbind(evaluate(B, test_A_normal, "A_clean"),
                 evaluate(B, test_B[[k]], "B_contaminated", use_p_true = FALSE, split_outliers = TRUE),
                 coef_rows(B))
    out[[k + 1]] <- cbind(exp = "E2", rep = r, n = n_E2, errors = "Normal",
                          type = grid_E2$type[k], eps = grid_E2$eps[k], res)
  }
  do.call(rbind, out)
}

## ---- 8. Experiment 3: misspecified latent errors ------------------------------
n_E3 <- c(500, 2000)

run_E3 <- function(r) {
  out <- list()
  for (en in names(errors)) for (n in n_E3) {
    set.seed(base_seed + 3e5 + r)
    tr <- gen_clean(n, errors[[en]])
    B  <- fit_all(tr, est_E3)
    res <- rbind(evaluate(B, test_E3[[en]], "A_clean"), coef_rows(B))
    out[[paste(en, n)]] <- cbind(exp = "E3", rep = r, n = n, errors = en,
                                 type = "none", eps = 0, res)
  }
  do.call(rbind, out)
}

## ---- 9. Run ---------------------------------------------------------------------
timed <- function(label, expr) {
  t0 <- Sys.time(); res <- expr
  cat(sprintf("%s finished in %.1f min\n", label, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res
}
res_E1 <- timed("E1", do.call(rbind, par_lapply(seq_len(R_E1), run_E1)))
res_E2 <- timed("E2", do.call(rbind, par_lapply(seq_len(R_E2), run_E2)))
res_E3 <- timed("E3", do.call(rbind, par_lapply(seq_len(R_E3), run_E3)))
results <- rbind(res_E1, res_E2, res_E3)
saveRDS(results, file.path(out_dir, "results_raw.rds"))

## ---- 10. Summaries ------------------------------------------------------------
# Number of failed fits per experiment and estimator (should be ~0)
fails <- aggregate(value ~ exp + estimator, data = subset(results, metric == "failed"), FUN = sum)
print(fails)

# Mean and Monte Carlo standard error per cell
summ <- function(dat) {
  key <- c("exp", "n", "errors", "type", "eps", "estimator", "test", "subset", "metric")
  agg <- aggregate(dat$value, by = dat[key], FUN = function(v)
    c(mean = mean(v, na.rm = TRUE), se = sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))))
  cbind(agg[key], mean = agg$x[, "mean"], se = agg$x[, "se"])
}

# Paired differences (estimator - MLE) within replication, with MC s.e. and
# the share of replications in which the estimator beats the MLE.
paired_diff <- function(dat, lower_is_better = TRUE) {
  key <- c("exp", "rep", "n", "errors", "type", "eps", "test", "subset", "metric")
  ref <- subset(dat, estimator == "MLE")[, c(key, "value")]
  names(ref)[names(ref) == "value"] <- "mle"
  m <- merge(subset(dat, estimator != "MLE"), ref, by = key)
  m$diff <- m$value - m$mle
  m$win  <- if (lower_is_better) m$value < m$mle else m$value > m$mle
  k2 <- setdiff(c(key, "estimator"), "rep")
  agg <- aggregate(cbind(diff = m$diff, win = m$win), by = m[k2], FUN = function(v) c(mean(v), sd(v) / sqrt(length(v))))
  cbind(agg[k2], mean_diff = agg$diff[, 1], se_diff = agg$diff[, 2], win_share = agg$win[, 1])
}

S <- summ(subset(results, test != "coef" | metric %in% c("b1", "cos_slopes")))
# Wide table: one column per estimator, cells "mean (MC s.e.)"
pretty_wide <- function(d, rows, digits = 4) {
  d$cell <- sprintf(paste0("%.", digits, "f (%.", digits, "f)"), d$mean, d$se)
  w <- reshape(d[, c(rows, "estimator", "cell")], idvar = rows, timevar = "estimator", direction = "wide")
  names(w) <- sub("^cell\\.", "", names(w))
  w <- w[, c(rows, intersect(est_E3, names(w)))]   # order: MLE, Rob_none, Rob_hat, Rob_MCD, Logit
  rownames(w) <- NULL
  w
}

# Table 1 - E1: cost of robustness on clean data
t1 <- subset(S, exp == "E1" & test == "A_clean" & metric %in% c("ExcessRisk", "Brier", "MCR", "AUC"))
t1 <- pretty_wide(t1[order(t1$metric, t1$n), ], c("metric", "n"))
write.csv(t1, file.path(out_dir, "table1_E1.csv"), row.names = FALSE); print(t1)

# Table 2 - E2: eps = 0.05, test set A (clean) vs B (contaminated)
t2 <- subset(S, exp == "E2" & eps %in% c(0, 0.05) & subset == "all" &
               metric %in% c("ExcessRisk", "Brier", "MCR"))
t2 <- pretty_wide(t2[order(t2$test, t2$type, t2$metric), ], c("type", "test", "metric"))
write.csv(t2, file.path(out_dir, "table2_E2.csv"), row.names = FALSE); print(t2)

# Table 2b - E2: contaminated test set split into regular and outlying points
t2b <- subset(S, exp == "E2" & eps == 0.05 & test == "B_contaminated" & subset != "all")
t2b <- pretty_wide(t2b[order(t2b$type, t2b$subset, t2b$metric), ], c("type", "subset", "metric"))
write.csv(t2b, file.path(out_dir, "table2b_E2_split.csv"), row.names = FALSE)

# Table 3 - E3: misspecified latent errors (excess risk x 1000, log-loss)
t3 <- subset(S, exp == "E3" & metric %in% c("ExcessRisk", "LogLoss", "MCR", "AUC", "cos_slopes"))
t3$mean[t3$metric == "ExcessRisk"] <- 1000 * t3$mean[t3$metric == "ExcessRisk"]
t3$se[t3$metric == "ExcessRisk"]   <- 1000 * t3$se[t3$metric == "ExcessRisk"]
t3$errors <- factor(t3$errors, levels = names(errors))
t3 <- pretty_wide(t3[order(t3$metric, t3$n, t3$errors), ], c("metric", "n", "errors"))
write.csv(t3, file.path(out_dir, "table3_E3.csv"), row.names = FALSE); print(t3)

# Paired differences vs MLE (main inferential comparison)
pred <- subset(results, test != "coef")
d_low  <- paired_diff(subset(pred, metric != "AUC"), lower_is_better = TRUE)
d_high <- paired_diff(subset(pred, metric == "AUC"), lower_is_better = FALSE)
diffs  <- rbind(d_low, d_high)
for (ex in c("E1", "E2", "E3"))
  write.csv(subset(diffs, exp == ex), file.path(out_dir, paste0("diff_", ex, ".csv")), row.names = FALSE)

## ---- 11. Figures -------------------------------------------------------------------
type_labels <- c(badlev_mod = "Bad leverage (-2,-2,-2)", badlev_far = "Bad leverage (-4,-4,-4)",
                 flip = "Label flips", goodlev = "Good leverage (-4,-4,-4)")
est_labels  <- c(MLE = "Probit MLE", Rob_none = "Robust (no x-weights)",
                 Rob_hat = "Robust (hat weights)", Rob_MCD = "Robust (MCD weights)", Logit = "Logit MLE")

# Figure 1 - E2: excess risk on the clean test set vs contamination level.
# The eps = 0 baseline is repeated in every panel.
f1 <- subset(S, exp == "E2" & test == "A_clean" & metric == "ExcessRisk")
base0 <- subset(f1, eps == 0)
f1 <- rbind(subset(f1, eps > 0),
            do.call(rbind, lapply(contam_types, function(tp) transform(base0, type = tp))))
f1$type <- factor(type_labels[f1$type], levels = type_labels)
f1$estimator <- factor(est_labels[f1$estimator], levels = est_labels)
g1 <- ggplot(f1, aes(x = 100 * eps, y = mean, colour = estimator, shape = estimator)) +
  geom_line() + geom_point(size = 1.8) +
  geom_errorbar(aes(ymin = pmax(mean - 2 * se, mean / 5), ymax = mean + 2 * se), width = 0.25) +
  facet_wrap(~ type, nrow = 1) +
  scale_y_log10() +
  labs(x = "Contamination level in training data (%)",
       y = expression("Excess risk  " * E(hat(p) - p)^2 * "  (log scale)"),
       colour = NULL, shape = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "figure1_E2.pdf"), g1, width = 9, height = 3.4)

# Figure 2 - E3: excess risk by latent error distribution
f2 <- subset(S, exp == "E3" & metric == "ExcessRisk")
f2$errors <- factor(f2$errors, levels = names(errors))
f2$estimator <- factor(est_labels[f2$estimator], levels = est_labels)
f2$n <- factor(paste("n =", f2$n), levels = paste("n =", n_E3))
g2 <- ggplot(f2, aes(x = errors, y = 1000 * mean, colour = estimator, shape = estimator)) +
  geom_point(position = position_dodge(width = 0.6), size = 1.8) +
  geom_errorbar(aes(ymin = 1000 * (mean - 2 * se), ymax = 1000 * (mean + 2 * se)),
                position = position_dodge(width = 0.6), width = 0.3) +
  facet_wrap(~ n, scales = "free_y") +
  labs(x = "Latent error distribution", y = expression("Excess risk" %*% 1000),
       colour = NULL, shape = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "figure2_E3.pdf"), g2, width = 8, height = 3.4)

sessionInfo()
