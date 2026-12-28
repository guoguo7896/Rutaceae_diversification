#!/usr/bin/env Rscript
# Usage: Rscript check_BAMM_ESS.R /path/to/BAMM [burnin=0.25]
# Each BAMM*_data directory is assessed separately; different priors are NOT replicates.
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else getwd()
burnin <- if (length(args) >= 2) as.numeric(args[2]) else 0.25
if (!is.finite(burnin) || burnin < 0 || burnin >= 1) stop("burnin must be in [0, 1).")
if (!requireNamespace("coda", quietly = TRUE)) stop('Install coda first: install.packages("coda")')
if (!dir.exists(root)) stop("Directory does not exist: ", root)
runs <- list.dirs(root, recursive = FALSE, full.names = TRUE)
runs <- runs[grepl("^BAMM.*_data$", basename(runs))]
if (!length(runs)) stop("No BAMM*_data directories found in: ", root)
out <- file.path(root, "ESS_diagnostics")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
threshold <- 200
results <- list()
errors <- list()
for (run in runs) {
  label <- basename(run)
  ans <- tryCatch({
    files <- list.files(run, pattern = "mcmc.*\\.(txt|csv)$", full.names = TRUE, ignore.case = TRUE)
    files <- files[!grepl("prior", basename(files), ignore.case = TRUE)]
    if (length(files) != 1L) stop("Expected one posterior MCMC file; found ", length(files), ": ", paste(basename(files), collapse = ", "))
    d <- read.csv(files[1], check.names = FALSE)
    names(d) <- trimws(names(d))
    required <- c("generation", "logLik", "N_shifts")
    if (!all(required %in% names(d))) stop("Missing columns: ", paste(setdiff(required, names(d)), collapse = ", "))
    if (nrow(d) < 20L) stop("Too few MCMC samples.")
    if (!is.numeric(d$generation) || any(!is.finite(d$generation))) stop("Invalid generations.")
    delta <- diff(d$generation)
    if (any(delta <= 0) || length(unique(delta)) != 1L) stop("Generations must increase at a constant sampling interval; check interrupted/restarted output.")
    n_drop <- floor(nrow(d) * burnin)
    post <- d[seq.int(n_drop + 1L, nrow(d)), , drop = FALSE]
    params <- intersect(c("logLik", "N_shifts", "logPrior", "eventRate"), names(post))
    tab <- do.call(rbind, lapply(params, function(p) {
      x <- post[[p]]
      valid <- is.numeric(x) && all(is.finite(x))
      constant <- valid && length(unique(x)) == 1L
      ess <- if (valid && !constant) tryCatch(as.numeric(coda::effectiveSize(coda::mcmc(x))), error = function(e) NA_real_) else NA_real_
      status <- if (!valid) "INVALID_VALUES" else if (constant) "CONSTANT_CHECK_MIXING" else if (!is.finite(ess)) "ESS_FAILED" else if (ess < threshold) "LOW_ESS" else "PASS_ESS"
      data.frame(run = label, parameter = p, burnin = burnin, n_total = nrow(d), n_discarded = n_drop, n_retained = nrow(post), first_generation = post$generation[1], last_generation = tail(post$generation, 1), mean = if (valid) mean(x) else NA_real_, ESS = ess, threshold = threshold, status = status, file = normalizePath(files[1], winslash = "/"))
    }))
    tab
  }, error = function(e) e)
  if (inherits(ans, "error")) {
    errors[[label]] <- data.frame(run = label, error = conditionMessage(ans))
    message(label, ": ERROR: ", conditionMessage(ans))
  } else {
    results[[label]] <- ans
    print(ans[, c("run", "parameter", "n_retained", "ESS", "status")], row.names = FALSE)
  }
}
if (length(results)) {
  combined <- do.call(rbind, results)
  write.csv(combined, file.path(out, "ESS_all_parameters.csv"), row.names = FALSE)
  summary <- do.call(rbind, lapply(results, function(x) {
    key <- x[x$parameter %in% c("logLik", "N_shifts"), ]
    data.frame(run = x$run[1], ESS_logLik = x$ESS[match("logLik", x$parameter)], ESS_N_shifts = x$ESS[match("N_shifts", x$parameter)], core_ESS_pass = all(key$status == "PASS_ESS"), all_parameter_ESS_pass = all(x$status == "PASS_ESS"))
  }))
  write.csv(summary, file.path(out, "ESS_summary.csv"), row.names = FALSE)
  cat("\nSummary (ESS alone does not establish convergence):\n")
  print(summary, row.names = FALSE)
}
if (length(errors)) write.csv(do.call(rbind, errors), file.path(out, "ESS_errors.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
cat("\nOutput: ", normalizePath(out, winslash = "/"), "\n", sep = "")
if (length(errors)) stop("Some runs failed; see ESS_errors.csv. Successful runs were saved.")
