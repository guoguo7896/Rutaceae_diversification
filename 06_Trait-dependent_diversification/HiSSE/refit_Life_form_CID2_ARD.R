library(hisse)
library(parallel)

OUT <- "results_ER_ARD_comparison/Life_form_CID2_refit"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Load existing ER and ARD CID2 fits
# ------------------------------------------------------------

read_fit <- function(path) {
  e <- new.env()
  load(path, envir = e)
  e$hisse.fit
}

er <- read_fit(
  "results_ER_ARD_comparison/Life_form.4.ER.Rsave"
)

ard <- read_fit(
  "results_KopGeo_settings/Life_form.4.Rsave"
)

# Use the inputs and model settings from the existing ARD fit.
phy <- ard$phy

stopifnot(
  isTRUE(all.equal(er$phy, ard$phy)),
  isTRUE(all.equal(er$data, ard$data)),
  isTRUE(all.equal(er$f, ard$f))
)

cat("Existing ER logLik:", er$loglik, "\n")
cat("Existing ARD logLik:", ard$loglik, "\n")

# ------------------------------------------------------------
# 2. Set alternative starting values
# ------------------------------------------------------------

# Set starting values based on the magnitude of the ER estimates.
p <- er$solution

tau <- median(
  p[c("turnover0A", "turnover0B")]
)

epsilon <- unname(p["eps0A"])

q <- median(
  p[c("q0A1A", "q1A0A", "q0A0B")]
)

stopifnot(
  all(is.finite(c(tau, epsilon, q)))
)

starts <- data.frame(
  turnover = pmax(tau * c(0.5, 1, 2, 1), 1e-6),
  eps = pmax(pmin(
    epsilon * c(1, 1, 1, 0.5),
    2.9
  ), 1e-6),
  transition = pmax(q * c(0.5, 1, 2, 1), 1e-6)
)

write.csv(
  starts,
  file.path(OUT, "starting_values.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. Run four independent optimization tasks in parallel
# ------------------------------------------------------------

run_one <- function(i) {

  fit.file <- file.path(
    OUT,
    paste0("Life_form.4.ARD.start", i, ".Rsave")
  )

  status.file <- file.path(
    OUT,
    paste0("start", i, "_status.csv")
  )

  log.file <- file.path(
    OUT,
    paste0("start", i, ".log")
  )

  # Reuse completed runs.
  if (file.exists(fit.file)) {

    old <- tryCatch(
      read_fit(fit.file),
      error = function(e) NULL
    )

    if (inherits(old, "hisse.fit") &&
        length(old$loglik) == 1L &&
        is.finite(old$loglik)) {

      result <- data.frame(
        start = i,
        logLik = old$loglik,
        AICc = old$AICc,
        error = ""
      )

      write.csv(result, status.file, row.names = FALSE)
      return(result)
    }
  }

  # Record outputs and warnings separately for each task.
  con <- file(log.file, open = "at")
  sink(con)
  sink(con, type = "message")

  on.exit({
    sink(type = "message")
    sink()
    close(con)
  }, add = TRUE)

  cat("\nStarted:", format(Sys.time()), "\n")
  print(starts[i, ])
  flush.console()

  result <- tryCatch({

    set.seed(20261112 + i)

    hisse.fit <- hisse(
      phy = phy,
      data = ard$data,
      f = ard$f,
      hidden.states = TRUE,
      turnover = c(1, 1, 2, 2),
      eps = c(1, 1, 1, 1),
      trans.rate = ard$trans.matrix,
      root.type = ard$root.type,
      root.p = ard$root.p,
      condition.on.survival = ard$condition.on.survival,
      starting.vals = as.numeric(unlist(starts[i, ])),
      sann = TRUE,
      sann.its = 20000
    )

    stopifnot(
      inherits(hisse.fit, "hisse.fit"),
      length(hisse.fit$loglik) == 1L,
      is.finite(hisse.fit$loglik),
      length(hisse.fit$AICc) == 1L,
      is.finite(hisse.fit$AICc)
    )

    save(
      phy,
      hisse.fit,
      file = fit.file
    )

    data.frame(
      start = i,
      logLik = hisse.fit$loglik,
      AICc = hisse.fit$AICc,
      error = ""
    )

  }, error = function(e) {

    cat("ERROR:", conditionMessage(e), "\n")

    data.frame(
      start = i,
      logLik = NA_real_,
      AICc = NA_real_,
      error = conditionMessage(e)
    )
  })

  write.csv(result, status.file, row.names = FALSE)

  cat("Finished:", format(Sys.time()), "\n")
  print(result)
  flush.console()

  result
}

RNGkind("L'Ecuyer-CMRG")
set.seed(20261112)

ans <- mclapply(
  1:4,
  run_one,
  mc.cores = 4,
  mc.set.seed = TRUE
)

tab <- do.call(rbind, ans)

write.csv(
  tab,
  file.path(OUT, "multistart_summary.csv"),
  row.names = FALSE
)

print(tab)

# ------------------------------------------------------------
# 4. Retain the highest likelihood across the original ARD fit and the additional fits
# ------------------------------------------------------------

best <- ard

for (i in tab$start[is.finite(tab$logLik)]) {

  candidate <- read_fit(
    file.path(
      OUT,
      paste0("Life_form.4.ARD.start", i, ".Rsave")
    )
  )

  if (candidate$loglik > best$loglik) {
    best <- candidate
  }
}

hisse.fit <- best

save(
  phy,
  hisse.fit,
  file = file.path(
    OUT,
    "Life_form.4.ARD.best.Rsave"
  )
)

check <- data.frame(
  model = c("ER_existing", "ARD_existing", "ARD_best"),
  logLik = c(er$loglik, ard$loglik, best$loglik),
  AICc = c(er$AICc, ard$AICc, best$AICc)
)

print(check)

write.csv(
  check,
  file.path(OUT, "refit_comparison.csv"),
  row.names = FALSE
)

cat(
  "\nUpdated ARD minus ER logLik:",
  best$loglik - er$loglik,
  "\n"
)

