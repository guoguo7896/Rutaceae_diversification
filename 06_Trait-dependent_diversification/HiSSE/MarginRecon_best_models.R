# ============================================================
# Marginal reconstruction under the best-supported HiSSE models
# Tip-specific diversification rates, Table S12 and Fig. 3
# ============================================================

library(hisse)
library(ape)
library(parallel)

# 1. General settings
OUT <- "path/"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

RUN_RECONSTRUCTION <- TRUE
REUSE_RECONSTRUCTION <- TRUE
N_WORKERS <- 6L
N_CORES_PER_TRAIT <- 4L

if (.Platform$OS.type == "windows") {
  N_WORKERS <- 1L
  N_CORES_PER_TRAIT <- 1L
}

# 2. Best-supported models for the six binary variables
jobs <- data.frame(
  trait = c("Leaves", "Geo", "Kop", "Fruit", "Thorn", "Life_form"),
  model = c("HiSSE_full", "HiSSE_full", "HiSSE_full", "CID2", "CID2", "CID2"),
  transition = c("ARD", "ER", "ARD", "ER", "ARD", "ARD"),
  file = c(
    "path/leaves.3.Rsave",
    "path/Geo.3.ER.Rsave",
    "path/Kop.3.Rsave",
    "path/fruit.4.ER.Rsave",
    "path/thorn.4.Rsave",
    "path/Life_form.4.ARD.best.Rsave"
  ),
  stringsAsFactors = FALSE
)

if (RUN_RECONSTRUCTION && !all(file.exists(jobs$file))) {
  stop("Missing fitted model files:\n",
       paste(jobs$file[!file.exists(jobs$file)], collapse = "\n"))
}

# 3. Trait labels, colors and rate definitions
state.colors <- c("0" = "#76A0C5", "1" = "#F6A65D")

state.labels <- list(
  Leaves = c("Simple", "Compound"),
  Geo = c("Non-tropical", "Tropical"),
  Kop = c("Non-tropical", "Tropical"),
  Fruit = c("Dry", "Fleshy"),
  Thorn = c("Unarmed", "Armed"),
  Life_form = c("Herbaceous", "Woody")
)

trait.labels <- c(
  Leaves = "Leaf structure",
  Geo = "Geography-based tropicality",
  Kop = "Climate-based tropicality",
  Fruit = "Fruit type",
  Thorn = "Armature",
  Life_form = "Life form"
)

rate.columns <- c("speciation", "extinction", "net.div")

get_prefix <- function(i) {
  file.path(OUT, paste(jobs$trait[i], jobs$model[i], jobs$transition[i], sep = "_"))
}

# 4. Identify species names in the tip-rate output
identify_species <- function(rates, tip.labels) {
  ids <- rownames(rates)

  if (!is.null(ids) && length(ids) == length(tip.labels) &&
      !anyDuplicated(ids) && setequal(ids, tip.labels)) {
    return(ids)
  }

  for (nm in names(rates)) {
    ids <- as.character(rates[[nm]])
    if (length(ids) == length(tip.labels) && !anyNA(ids) &&
        !anyDuplicated(ids) && setequal(ids, tip.labels)) {
      return(ids)
    }
  }

  stop("Cannot identify species names in tip-rate output.")
}

# 5. Summarize original-scale diversification rates for Table S12
summarize_rates <- function(tip.table, trait, model, transition) {
  stopifnot(
    all(rate.columns %in% names(tip.table)),
    all(tip.table$state %in% c("0", "1")),
    all(is.finite(as.matrix(tip.table[, rate.columns])))
  )

  rate.summary <- do.call(rbind, lapply(c("0", "1"), function(s) {
    z <- tip.table[tip.table$state == s, , drop = FALSE]
    stopifnot(nrow(z) > 0L)

    do.call(rbind, lapply(rate.columns, function(r) {
      v <- z[[r]]

      data.frame(
        trait = trait,
        variable = unname(trait.labels[trait]),
        model = model,
        transition = transition,
        state = s,
        state_label = state.labels[[trait]][as.integer(s) + 1L],
        rate = r,
        n = length(v),
        mean = mean(v),
        median = median(v),
        q25 = unname(quantile(v, 0.25)),
        q75 = unname(quantile(v, 0.75)),
        min = min(v),
        max = max(v),
        stringsAsFactors = FALSE
      )
    }))
  }))

  rownames(rate.summary) <- NULL
  return(rate.summary)
}

# 6. Marginal reconstruction and extraction of tip-specific rates
run_reconstruction <- function(i) {
  trait <- jobs$trait[i]
  model <- jobs$model[i]
  transition <- jobs$transition[i]
  prefix <- get_prefix(i)
  recon.file <- paste0(prefix, "_reconstruction.rds")

  # Load the best-supported fitted model
  e <- new.env()
  load(jobs$file[i], envir = e)

  if (!exists("hisse.fit", envir = e, inherits = FALSE)) {
    stop("The fitted model file does not contain hisse.fit: ", jobs$file[i])
  }

  best <- e$hisse.fit
  phy <- best$phy

  stopifnot(inherits(best, "hisse.fit"), inherits(phy, "phylo"))

  cat("\nTrait:", trait, "\nModel:", model, "\nTransition:", transition,
      "\nTips:", Ntip(phy), "\n")
  flush.console()

  # Extract joint-state diversification parameters
  states <- c("0A", "1A", "0B", "1B")
  tau <- as.numeric(best$solution[paste0("turnover", states)])
  epsilon <- as.numeric(best$solution[paste0("eps", states)])

  stopifnot(all(is.finite(tau)), all(is.finite(epsilon)))

  joint.parameters <- data.frame(
    joint_state = states,
    turnover = tau,
    extinction_fraction = epsilon,
    speciation = tau / (1 + epsilon),
    extinction = tau * epsilon / (1 + epsilon),
    net.div = tau * (1 - epsilon) / (1 + epsilon)
  )

  write.csv(joint.parameters, paste0(prefix, "_joint_state_parameters.csv"),
            row.names = FALSE)

  # Perform marginal ancestral-state reconstruction
  if (REUSE_RECONSTRUCTION && file.exists(recon.file)) {
    cat("Reading existing reconstruction:", recon.file, "\n")
    recon <- readRDS(recon.file)
  } else {
    cat("Starting marginal reconstruction...\n")
    flush.console()

    recon <- MarginReconHiSSE(
      phy = phy,
      data = best$data,
      f = best$f,
      pars = best$solution,
      hidden.states = 2,
      root.type = best$root.type,
      root.p = best$root.p,
      condition.on.survival = best$condition.on.survival,
      AIC = best$AIC,
      n.cores = N_CORES_PER_TRAIT
    )

    saveRDS(recon, recon.file)
  }

  cat("\nTip-state probabilities:\n")
  print(head(recon$tip.mat))

  # Extract marginal tip-specific diversification rates
  raw.rates <- GetModelAveRates(recon, type = "tips")
  saveRDS(raw.rates, paste0(prefix, "_raw_tip_rates.rds"))

  rates <- as.data.frame(raw.rates)
  stopifnot(all(rate.columns %in% names(rates)))

  species <- identify_species(rates, phy$tip.label)

  # Match observed trait states to species
  observed <- as.data.frame(best$data)
  observed.species <- as.character(observed[[1]])
  observed.state <- as.character(observed[[2]])

  stopifnot(
    !anyDuplicated(observed.species),
    !anyNA(observed.state),
    all(observed.state %in% c("0", "1"))
  )

  idx <- match(species, observed.species)
  stopifnot(!anyNA(idx))

  tip.table <- data.frame(
    Species = species,
    state = observed.state[idx],
    trait = trait,
    model = model,
    transition = transition,
    speciation = as.numeric(rates$speciation),
    extinction = as.numeric(rates$extinction),
    net.div = as.numeric(rates$net.div),
    stringsAsFactors = FALSE
  )

  # Arrange species in phylogenetic tip order
  tip.table <- tip.table[match(phy$tip.label, tip.table$Species), , drop = FALSE]

  stopifnot(
    !anyNA(tip.table$Species),
    !anyDuplicated(tip.table$Species),
    nrow(tip.table) == Ntip(phy),
    all(is.finite(as.matrix(tip.table[, rate.columns])))
  )

  # Export tip-specific rates and original-scale summaries
  write.csv(tip.table, paste0(prefix, "_tip_rates.csv"), row.names = FALSE)

  rate.summary <- summarize_rates(tip.table, trait, model, transition)
  write.csv(rate.summary, paste0(prefix, "_rate_summary.csv"), row.names = FALSE)

  cat("\nCompleted:", trait, "\n")
  flush.console()

  data.frame(
    trait = trait,
    model = model,
    transition = transition,
    n_tips = Ntip(phy),
    status = "completed",
    error = "",
    stringsAsFactors = FALSE
  )
}

# 7. Separate log and status files for each trait
run_trait <- function(i) {
  trait <- jobs$trait[i]
  log.file <- file.path(OUT, paste0(trait, "_reconstruction.log"))
  con <- file(log.file, open = "at")

  sink(con)
  sink(con, type = "message")

  on.exit({
    sink(type = "message")
    sink()
    close(con)
  }, add = TRUE)

  cat("\nStarted:", format(Sys.time()), "\n")
  flush.console()

  result <- tryCatch(
    run_reconstruction(i),
    error = function(e) {
      cat("ERROR:", conditionMessage(e), "\n")

      data.frame(
        trait = jobs$trait[i],
        model = jobs$model[i],
        transition = jobs$transition[i],
        n_tips = NA_integer_,
        status = "failed",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      )
    }
  )

  write.csv(result, file.path(OUT, paste0(trait, "_status.csv")), row.names = FALSE)

  cat("Finished:", format(Sys.time()), "\n")
  print(result)
  flush.console()

  return(result)
}

# 8. Run marginal reconstruction for all six variables
if (RUN_RECONSTRUCTION) {
  cat("Parallel traits:", N_WORKERS, "\nCores per trait:", N_CORES_PER_TRAIT, "\n")

  status.list <- parallel::mclapply(
    seq_len(nrow(jobs)),
    run_trait,
    mc.cores = N_WORKERS,
    mc.preschedule = FALSE,
    mc.allow.recursive = TRUE
  )

  if (!all(vapply(status.list, is.data.frame, logical(1)))) {
    stop("One or more reconstruction workers failed.")
  }

  status.table <- do.call(rbind, status.list)
  write.csv(status.table, file.path(OUT, "reconstruction_status.csv"), row.names = FALSE)
  print(status.table)

  if (any(status.table$status != "completed")) {
    stop("One or more reconstructions failed. Inspect the corresponding log files.")
  }
}

# 9. Read exported tip-specific rate tables
read_tip_rates <- function(i) {
  file <- paste0(get_prefix(i), "_tip_rates.csv")

  if (!file.exists(file)) stop("Missing tip-rate file: ", file)

  d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  required.columns <- c("Species", "state", "trait", "model", "transition", rate.columns)

  if (!all(required.columns %in% names(d))) {
    stop("Missing required columns in: ", file)
  }

  d$state <- as.character(d$state)

  stopifnot(
    !anyDuplicated(d$Species),
    !anyNA(d$Species),
    !anyNA(d$state),
    all(d$state %in% c("0", "1")),
    all(d$trait == jobs$trait[i]),
    all(d$model == jobs$model[i]),
    all(d$transition == jobs$transition[i]),
    all(is.finite(as.matrix(d[, rate.columns])))
  )

  return(d)
}

# 10. Generate combined original-scale rate summaries for Table S12
tip.files <- vapply(seq_len(nrow(jobs)), function(i) {
  paste0(get_prefix(i), "_tip_rates.csv")
}, character(1))

if (all(file.exists(tip.files))) {
  all.summaries <- lapply(seq_len(nrow(jobs)), function(i) {
    d <- read_tip_rates(i)
    summarize_rates(d, jobs$trait[i], jobs$model[i], jobs$transition[i])
  })

  Table_S12 <- do.call(rbind, all.summaries)
  rownames(Table_S12) <- NULL

  write.csv(Table_S12, file.path(OUT, "Table_S12_rate_summary.csv"), row.names = FALSE)

  # Format medians and interquartile ranges
  Table_S12$median_IQR <- sprintf(
    "%.3f [%.3f, %.3f]",
    Table_S12$median, Table_S12$q25, Table_S12$q75
  )

  Table_S12_formatted <- reshape(
    Table_S12[, c("trait", "variable", "state", "state_label", "n", "rate", "median_IQR")],
    idvar = c("trait", "variable", "state", "state_label", "n"),
    timevar = "rate",
    direction = "wide"
  )

  names(Table_S12_formatted) <- sub("^median_IQR\\.", "", names(Table_S12_formatted))

  Table_S12_formatted <- Table_S12_formatted[, c(
    "variable", "state_label", "n", "speciation", "extinction", "net.div"
  )]

  names(Table_S12_formatted) <- c(
    "Variable", "Observed state", "n", "Speciation", "Extinction", "Net diversification"
  )

  write.csv(Table_S12_formatted, file.path(OUT, "Table_S12_formatted.csv"),
            row.names = FALSE)

  cat("\nTable S12 summaries exported successfully.\n")
} else {
  message("Some tip-rate files are unavailable. The combined Table S12 summary was skipped.")
}

# ============================================================
# 11. Prepare data for Fig. 3
# ============================================================

# Include only variables for which HiSSE-full was best supported
fig3.traits <- c("Leaves", "Geo", "Kop")
fig3.index <- match(fig3.traits, jobs$trait)

stopifnot(!anyNA(fig3.index), all(jobs$model[fig3.index] == "HiSSE_full"))

fig3.data <- lapply(fig3.index, read_tip_rates)
names(fig3.data) <- fig3.traits

# Check that all net diversification rates are positive
for (trait in fig3.traits) {
  d <- fig3.data[[trait]]

  if (any(!is.finite(d$net.div)) || any(d$net.div <= 0)) {
    stop("Log10 transformation requires positive finite rates: ", trait)
  }

  if (!all(c("0", "1") %in% d$state)) {
    stop("Both observed states are required for: ", trait)
  }
}

# 12. Calculate boxplot statistics on log10-transformed rates
calculate_boxplot_stats <- function(d, trait) {
  group <- factor(d$state, levels = c("0", "1"))
  rates <- split(d$net.div, group)

  # Transform individual observations before calculating boxplot statistics
  log.rates <- lapply(rates, log10)

  bp <- boxplot(log.rates, range = 1.5, plot = FALSE)
  bp$names <- state.labels[[trait]]

  return(bp)
}

fig3.stats <- lapply(fig3.traits, function(trait) {
  calculate_boxplot_stats(fig3.data[[trait]], trait)
})

names(fig3.stats) <- fig3.traits

# 13. Export back-transformed boxplot statistics
boxplot.summary <- do.call(rbind, lapply(fig3.traits, function(trait) {
  bp <- fig3.stats[[trait]]

  data.frame(
    trait = trait,
    state = c("0", "1"),
    state_label = bp$names,
    n = bp$n,
    lower_whisker = 10^bp$stats[1, ],
    lower_hinge = 10^bp$stats[2, ],
    median = 10^bp$stats[3, ],
    upper_hinge = 10^bp$stats[4, ],
    upper_whisker = 10^bp$stats[5, ],
    notch_lower = 10^bp$conf[1, ],
    notch_upper = 10^bp$conf[2, ],
    n_outliers = tabulate(bp$group, nbins = 2L),
    stringsAsFactors = FALSE
  )
}))

rownames(boxplot.summary) <- NULL
write.csv(boxplot.summary, file.path(OUT, "Fig3_boxplot_statistics.csv"), row.names = FALSE)

# 14. Define plotting settings for Fig. 3
panel.labels <- c(Leaves = "(a)", Geo = "(b)", Kop = "(c)")

panel.models <- c(
  Leaves = "HiSSE-full (ARD-like)",
  Geo = "HiSSE-full (ER-like)",
  Kop = "HiSSE-full (ARD-like)"
)

axis.ticks <- c(
  0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08,
  0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.80, 1.00
)

# 15. Draw individual panels
plot_fig3_panel <- function(trait) {
  bp <- fig3.stats[[trait]]
  d <- fig3.data[[trait]]

  # Determine plotting limits including outliers and notch intervals
  limits <- range(c(log10(d$net.div), bp$stats, bp$conf), finite = TRUE)
  padding <- max(diff(limits) * 0.08, 0.025)
  ylim <- limits + c(-padding, padding)

  # Display original rate values at logarithmic positions
  ticks <- axis.ticks[log10(axis.ticks) >= ylim[1] & log10(axis.ticks) <= ylim[2]]

  if (length(ticks) > 7L) {
    idx <- unique(round(seq(1, length(ticks), length.out = 7)))
    ticks <- ticks[idx]
  }

  # Draw notched boxplots using log10-scale statistics
  bxp(
    bp,
    notch = TRUE,
    outline = TRUE,
    boxfill = unname(state.colors),
    boxcol = "gray20",
    boxwex = 0.52,
    boxlwd = 1.2,
    medcol = "black",
    medlwd = 2.5,
    whiskcol = "gray20",
    whisklty = 2,
    whisklwd = 1.1,
    staplecol = "gray20",
    staplelwd = 1.1,
    outpch = 16,
    outcol = "gray20",
    outcex = 0.48,
    xaxt = "n",
    yaxt = "n",
    ylim = ylim,
    yaxs = "i",
    frame.plot = FALSE,
    show.names = FALSE
  )

  # Observed trait states
  axis(1, at = 1:2, labels = state.labels[[trait]], tick = FALSE,
       line = 0, cex.axis = 0.88)

  # Original-scale net diversification rate labels
  axis(2, at = log10(ticks), labels = sprintf("%.2f", ticks),
       las = 1, cex.axis = 0.85, lwd = 1, lwd.ticks = 1, tck = -0.02)

  box(bty = "l", lwd = 1)

  # Sample sizes
  mtext(paste0("n = ", bp$n), side = 1, at = 1:2, line = 2, cex = 0.78)

  # Panel identifiers and trait names
  mtext(paste(panel.labels[trait], trait.labels[trait]), side = 3,
        line = 2.1, adj = 0, font = 2, cex = 0.89)

  # Best-supported model specifications
  mtext(panel.models[trait], side = 3, line = 0.65, adj = 0.5, cex = 0.82)
}

# 16. Draw the combined three-panel figure
draw_fig3 <- function() {
  old.par <- par(no.readonly = TRUE)
  on.exit(par(old.par), add = TRUE)

  par(
    mfrow = c(1, 3),
    mar = c(4.5, 3.8, 4.2, 0.9),
    oma = c(0.5, 2.8, 0.5, 0.5),
    mgp = c(2.5, 0.75, 0),
    family = "sans",
    las = 1,
    bty = "l",
    cex = 1
  )

  plot_fig3_panel("Leaves")
  plot_fig3_panel("Geo")
  plot_fig3_panel("Kop")

  mtext(expression("Net diversification rate" ~ (Myr^{-1})),
        side = 2, outer = TRUE, line = 1, las = 0, cex = 1.05)
}

# 17. Export Fig. 3 as PDF and high-resolution PNG
pdf(file.path(OUT, "Fig3_net_diversification.pdf"),
    width = 10.8, height = 4.5, useDingbats = FALSE)
draw_fig3()
dev.off()

png(file.path(OUT, "Fig3_net_diversification.png"),
    width = 10.8, height = 4.5, units = "in", res = 600, bg = "white")
draw_fig3()
dev.off()

# 18. Report final statistics and software versions
print(boxplot.summary[, c("trait", "state_label", "n", "median", "n_outliers")])

capture.output(sessionInfo(), file = file.path(OUT, "sessionInfo.txt"))

cat("\nAnalysis completed successfully.\n")
cat("Output directory:", normalizePath(OUT), "\n")