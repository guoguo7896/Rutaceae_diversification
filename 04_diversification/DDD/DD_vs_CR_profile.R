# DD_vs_CR_profile.R
options(warn = 1)
suppressMessages({library(DDD); library(ape)})
stopifnot(as.character(packageVersion("DDD")) == "5.2.5")

TOTAL <- 2207L
out   <- "results/DD_profile"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Input data ----
tr <- read.tree("path/modified_tree_with_map.tre")
stopifnot(is.ultrametric(tr), is.rooted(tr), Ntip(tr) == 764)
bt      <- sort(as.numeric(branching.times(tr)), decreasing = TRUE)
missing <- TOTAL - Ntip(tr)                    # 1443
tree_md5 <- unname(tools::md5sum("path/modified_tree_with_map.tre"))

# ---- 2. Load stable_cr functions; main() is not executed when sourced ----
source("./repair_CR.R")

# ---- 3. Patch integer overflow in DDD's dd_loglik1 ----
local({
  ns <- loadNamespace("DDD"); name <- "dd_loglik1"
  fun  <- get(name, envir = ns)
  code <- paste(deparse(body(fun)), collapse = "\n")
  old <- "(2:(lx + 1)) * (3:(lx + 2))"
  new <- "as.double(2:(lx + 1)) * (3:(lx + 2))"
  if (!grepl(old, code, fixed = TRUE)) stop("Expected expression not found; do not patch.")
  body(fun) <- parse(text = gsub(old, new, code, fixed = TRUE))[[1]]
  unlockBinding(name, ns); assign(name, fun, envir = ns); lockBinding(name, ns)
  cat("Applied DDD integer-overflow patch to dd_loglik1\n")
})

# ---- 4. DD likelihood (linear DD; cond = 1, soc = 2, btorph = 1) ----
eval_dd <- function(p, mult = 2, atol = 1e-9, rtol = 1e-7, quiet = FALSE) {
  t <- system.time(ll <- tryCatch(
    DDD::dd_loglik(pars1 = p,
      pars2 = c(res = mult * TOTAL, ddmodel = 1, cond = 1, btorph = 1, verbose = 0,
                soc = 2, abstolint = atol, reltolint = rtol, probs_threshold = 0),
      brts = bt, missnumspec = missing,
      methode = "odeint::runge_kutta_cash_karp54"),
    error = function(e) -Inf))
  if (!quiet) cat(sprintf("mult %g  lambda %.5f mu %.5f K %.1f  logLik %.3f  %.1fs\n",
                          mult, p[1], p[2], p[3], ll, t[3]))
  ll
}
# Resolution check: require finite 1x and 2x evaluations differing by <= 0.5; otherwise treat the result as a numerical artifact.
eval_safe <- function(p, tol = 0.5) {
  l1 <- eval_dd(p, 1, quiet = TRUE); l2 <- eval_dd(p, 2, quiet = TRUE)
  if (!is.finite(l1) || !is.finite(l2) || abs(l1 - l2) > tol) return(NA_real_)
  l2
}

mode <- commandArgs(TRUE); mode <- if (length(mode)) mode[1] else "summary"

## ---- 5. CR ----------------------------------------------------------------
if (mode == "cr") {
  starts <- rbind(c(.1,.005), c(.2,.05), c(.4,.2), c(.15,.1), c(.7,.43))
  recs <- lapply(seq_len(nrow(starts)), function(i) {
    f <- optim(log(starts[i, ]), function(x) -stable_cr(exp(x), bt, missing),
               method = "Nelder-Mead", control = list(maxit = 1500, reltol = 1e-10))
    data.frame(start = i, lambda = exp(f$par[1]), mu = exp(f$par[2]),
               logLik = -f$value, conv = f$convergence)
  })
  b0 <- optimize(function(x) -stable_cr(c(exp(x), 0), bt, missing),
                 interval = log(c(1e-5, 10)), tol = 1e-9)
  recs[[6]] <- data.frame(start = 6, lambda = exp(b0$minimum), mu = 0,
                          logLik = -b0$objective, conv = 0)
  tab <- do.call(rbind, recs); tab$k <- 2; tab$AIC <- 2 * tab$k - 2 * tab$logLik
  write.csv(tab, file.path(out, "CR_fits.csv"), row.names = FALSE); print(tab)

# ---- 6. Consistency check ----
} else if (mode == "consistency") {
  cr <- read.csv(file.path(out, "CR_fits.csv"))
  # Retain valid, converged fits, including the mu = 0 boundary.
  cr <- cr[
    !is.na(cr$conv) & cr$conv == 0 &
      is.finite(cr$lambda) & cr$lambda > 0 &
      is.finite(cr$mu) & cr$mu >= 0 &
      is.finite(cr$logLik),
    , drop = FALSE
  ]
  
  if (!nrow(cr)) stop("No valid, converged CR fit.")
  
  # Select the fit with the highest log likelihood.
  cr <- cr[which.max(cr$logLik), , drop = FALSE]
  cat("CR logLik (stable_cr):", cr$logLik, "\n")
  rows <- lapply(c(1e4, 1e5), function(K)
    data.frame(K = K, logLik_DD = eval_dd(c(cr$lambda, cr$mu, K), mult = 1)))
  tab <- do.call(rbind, rows); tab$diff_vs_CR <- tab$logLik_DD - cr$logLik
  write.csv(tab, file.path(out, "consistency.csv"), row.names = FALSE); print(tab)

# ---- 7. Likelihood profile ----
} else if (mode == "profile") {
  Kmult <- c(1.2, 1.5, 2, 3, 5, 10)
  fn <- file.path(out, "DD_profile.csv")
  for (km in Kmult) {
    K <- km * TOTAL
    f <- optim(log(c(0.21, 0.14)), function(x) {
        p <- exp(x)
        if (p[2] < 0.05 || any(p > 10)) return(1e20)   # Avoid numerically unstable regions with very small mu.
        ll <- eval_safe(c(p, K))
        if (is.na(ll)) 1e20 else -ll
      }, method = "Nelder-Mead", control = list(maxit = 150, reltol = 1e-7))
    row <- data.frame(Kmult = km, K = K, lambda = exp(f$par[1]), mu = exp(f$par[2]),
                      logLik = -f$value, conv = f$convergence, tree_md5 = tree_md5)
    write.table(row, fn, sep = ",", row.names = FALSE,
                col.names = !file.exists(fn), append = file.exists(fn))
    print(row[, 1:6])
  }

# ---- 8. Higher-resolution checks for K = 3x and 10x ----
} else if (mode == "recheck") {
  prof <- read.csv(file.path(out, "DD_profile.csv"))
  rows <- list()
  for (km in c(3, 10)) {
    r <- prof[prof$Kmult == km, ]; p <- c(r$lambda, r$mu, r$K)
    for (mult in c(1, 2, 5)) {
      rows[[length(rows) + 1L]] <- data.frame(Kmult = km, mult = mult,
        logLik = eval_dd(p, mult, 1e-12, 1e-10))
      write.csv(do.call(rbind, rows), file.path(out, "recheck.csv"), row.names = FALSE)
    }
  }
  print(do.call(rbind, rows))

## ---- 9. summary -----------------------------------------------------------------
} else if (mode == "summary") {
  cr <- read.csv(file.path(out, "CR_fits.csv"))
    # Retain valid, converged fits, including the mu = 0 boundary.
  cr <- cr[
    !is.na(cr$conv) & cr$conv == 0 &
      is.finite(cr$lambda) & cr$lambda > 0 &
      is.finite(cr$mu) & cr$mu >= 0 &
      is.finite(cr$logLik),
    , drop = FALSE
  ]
  
  if (!nrow(cr)) stop("No valid, converged CR fit.")
  
  # Select the fit with the highest log likelihood.
  cr <- cr[which.max(cr$logLik), , drop = FALSE]
  prof <- read.csv(file.path(out, "DD_profile.csv"))
  prof$k <- 2; prof$AIC <- 2 * prof$k - 2 * prof$logLik
  prof$dLogLik_vs_CR <- prof$logLik - cr$logLik
  prof$dAIC_vs_CR    <- prof$AIC - (4 - 2 * cr$logLik)
  write.csv(prof, file.path(out, "DD_profile_summary.csv"), row.names = FALSE)
  cat(sprintf("CR: lambda=%.4f mu=%.4f logLik=%.3f AIC=%.3f\n",
              cr$lambda, cr$mu, cr$logLik, 4 - 2 * cr$logLik))
  print(prof[, c("Kmult","K","lambda","mu","logLik","dLogLik_vs_CR","AIC","dAIC_vs_CR","conv")])
} else stop("Use cr | consistency | profile | recheck | summary")
