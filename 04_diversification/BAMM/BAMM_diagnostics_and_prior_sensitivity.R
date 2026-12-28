#!/usr/bin/env Rscript

library(ape)
library(coda)
library(BAMMtools)

# 1. General settings
root <- "path/"
burn <- 0.25
priors <- c(1, 10, 50)
ess_threshold <- 200
shift_threshold <- 5

stopifnot(is.finite(burn), burn >= 0, burn < 1)

root <- normalizePath(root, winslash = "/", mustWork = TRUE)
out <- file.path(root, "results_prior_sensitivity")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

wc <- function(x, filename) {
  write.csv(x, file.path(out, filename), row.names = FALSE, na = "")
}

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))

settings <- data.frame(
  expectedNumberOfShifts = priors,
  burnin = burn,
  ESS_threshold = ess_threshold,
  shift_threshold = shift_threshold
)

wc(settings, "analysis_settings.csv")

# 2. Read the reference phylogeny
phy <- ape::read.tree(file.path(root, "modified_tree_with_map.tre"))

stopifnot(
  ape::is.ultrametric(phy),
  ape::is.binary(phy),
  !anyDuplicated(phy$tip.label)
)

# Calculate node ages and branch boundaries
bt <- ape::branching.times(phy)
H <- max(bt)
node_age <- numeric(ape::Ntip(phy) + phy$Nnode)
node_age[as.integer(names(bt))] <- bt

pa <- node_age[phy$edge[, 1]]
ch <- node_age[phy$edge[, 2]]
rn <- setdiff(phy$edge[, 1], phy$edge[, 2])[1]

cat("Number of species:", ape::Ntip(phy), "\n")
cat("Crown age:", H, "Ma\n")

# 3. Locate BAMM output directories
find_run <- function(prior) {
  d <- file.path(root, paste0("BAMM", prior, "_data"))

  if (!dir.exists(d)) {
    stop("Missing BAMM directory: ", d)
  }

  return(d)
}

# Locate MCMC and event-data files
find_file <- function(d, kind) {
  z <- list.files(d, full.names = TRUE)

  pattern <- if (kind == "mcmc") {
    "mcmc.*\\.(txt|csv)$"
  } else {
    "event.*data.*\\.(txt|csv)$"
  }

  z <- z[grepl(pattern, basename(z), ignore.case = TRUE) &
         !grepl("prior", basename(z), ignore.case = TRUE)]

  if (length(z) != 1L) {
    stop("Ambiguous or missing ", kind, " file in ", d, ": ",
         paste(z, collapse = ", "))
  }

  return(z)
}

# 4. Read BAMM MCMC samples and posterior events
load_run <- function(prior, events = TRUE) {
  d <- find_run(prior)
  m <- read.csv(find_file(d, "mcmc"))

  required <- c("generation", "logLik", "N_shifts", "logPrior", "eventRate")
  stopifnot(all(required %in% names(m)))

  if (any(!is.finite(as.matrix(m[, required]))) ||
      any(diff(m$generation) <= 0) ||
      length(unique(diff(m$generation))) != 1L) {
    stop("Invalid MCMC samples: ", d)
  }

  # Discard the first 25% of MCMC samples
  first_sample <- floor(nrow(m) * burn) + 1L
  post <- m[seq.int(first_sample, nrow(m)), , drop = FALSE]

  if (nrow(post) < 20L) {
    stop("Too few retained MCMC samples for prior ", prior)
  }

  ev <- NULL

  if (events) {
    ev <- read.csv(find_file(d, "events"), stringsAsFactors = FALSE)

    stopifnot(all(c("generation", "leftchild", "rightchild", "abstime") %in% names(ev)))

    # Retain events from post-burn-in generations
    ev <- ev[ev$generation %in% post$generation, , drop = FALSE]

    if (nrow(ev) == 0L) {
      stop("No matching posterior events for prior ", prior)
    }

    # Identify the phylogenetic node associated with each event
    pairs <- unique(ev[, c("leftchild", "rightchild")])

    tag <- function(x) {
      paste(x$leftchild, x$rightchild, sep = "|")
    }

    nodes <- vapply(seq_len(nrow(pairs)), function(i) {
      tips <- unique(na.omit(as.character(unlist(pairs[i, ], use.names = FALSE))))
      tips <- tips[nzchar(tips)]

      if (!length(tips) || !all(tips %in% phy$tip.label)) {
        stop("Unmatched event tip anchors for prior ", prior)
      }

      if (length(tips) == 1L) {
        return(as.integer(match(tips, phy$tip.label)))
      }

      return(as.integer(ape::getMRCA(phy, tips)))
    }, integer(1))

    ev$node <- nodes[match(tag(ev), tag(pairs))]

    # Convert absolute event times to ages before the present
    ev$age <- H - ev$abstime

    # Exclude the root event
    ev <- ev[ev$node != rn, , drop = FALSE]

    # Match events to branches of the reference phylogeny
    ev$edge <- match(ev$node, phy$edge[, 2])

    if (anyNA(ev$edge) || any(!is.finite(ev$age)) ||
        any(ev$age < ch[ev$edge] - 1e-3 |
            ev$age > pa[ev$edge] + 1e-3)) {
      stop("Event branch or age mismatch for prior ", prior)
    }

    # Correct minor rounding errors in BAMM event times
    ev$age <- pmax(ch[ev$edge], pmin(pa[ev$edge], ev$age))

    # Verify consistency between MCMC shift counts and event records
    counts <- tabulate(match(ev$generation, post$generation), nbins = nrow(post))

    if (any(counts != post$N_shifts)) {
      stop("Event and MCMC shift counts disagree for prior ", prior)
    }
  }

  return(list(prior = prior, dir = d, mcmc = m, m = post, events = ev))
}

# 5. Calculate effective sample sizes
ess_table <- function(r) {
  parameters <- c("logLik", "N_shifts", "logPrior", "eventRate")

  do.call(rbind, lapply(parameters, function(k) {
    x <- r$m[[k]]

    ess <- if (length(unique(x)) < 2L) {
      NA_real_
    } else {
      as.numeric(coda::effectiveSize(x))
    }

    status <- if (!is.finite(ess)) {
      "CONSTANT_OR_FAILED"
    } else if (ess >= ess_threshold) {
      "PASS"
    } else {
      "LOW"
    }

    data.frame(
      prior = r$prior,
      parameter = k,
      ESS = ess,
      status = status,
      retained = length(x),
      stringsAsFactors = FALSE
    )
  }))
}

# 6. Identify reference shift-bearing branches (Table S6)
read_reference_shifts <- function() {
  z <- read.csv(file.path(root, "shifts.csv"), stringsAsFactors = FALSE)

  required <- c("shift_id", "parent_age", "child_age", "shift_age")
  stopifnot(all(required %in% names(z)))

  # Match reference branches using parent and descendant node ages
  z$edge <- vapply(seq_len(nrow(z)), function(i) {
    e <- which(
      abs(pa - z$parent_age[i]) <= 0.025 &
      abs(ch - z$child_age[i]) <= 0.025
    )

    if (length(e) != 1L) {
      stop("Ambiguous branch match for reference shift ", z$shift_id[i])
    }

    return(as.integer(e))
  }, integer(1))

  stopifnot(
    nrow(z) == 9L,
    !anyDuplicated(z$shift_id),
    !anyDuplicated(z$edge),
    all(z$shift_age >= ch[z$edge]),
    all(z$shift_age <= pa[z$edge])
  )

  z$child_node <- phy$edge[z$edge, 2]

  return(z)
}

# ============================================================
# 7. MCMC convergence diagnostics
# ============================================================

plot_traces <- function(r) {
  d <- r$mcmc
  parameters <- c("logLik", "N_shifts", "logPrior", "eventRate")

  pdf(file.path(out, paste0("trace_prior_", r$prior, ".pdf")),
      width = 10, height = 9)

  on.exit(dev.off(), add = TRUE)

  par(mfrow = c(4, 1), mar = c(3.5, 4.5, 2, 1))

  for (k in parameters) {
    plot(d$generation, d[[k]], type = "l",
         xlab = "Generation", ylab = k,
         main = paste("Expected number of shifts =", r$prior),
         col = "gray30", lwd = 0.6)

    abline(v = r$m$generation[1], col = "red", lty = 2, lwd = 1.5)
  }
}

diagnostics <- list()

for (pr in priors) {
  cat("\nChecking MCMC diagnostics for prior", pr, "\n")

  r <- load_run(pr, events = FALSE)
  diagnostics[[as.character(pr)]] <- ess_table(r)

  plot_traces(r)
}

ess_results <- do.call(rbind, diagnostics)
rownames(ess_results) <- NULL

wc(ess_results, "ESS.csv")
print(ess_results)

cat("\nInspect MCMC trace plots for convergence.\n")

# Require adequate ESS before proceeding
if (any(ess_results$status != "PASS")) {
  stop("One or more MCMC parameters failed the ESS criterion. Inspect ESS.csv.")
}

# ============================================================
# 8. Prior-sensitivity analysis
# ============================================================

pub <- read_reference_shifts()
wc(pub, "reference_shift_branches.csv")

summ <- list()
dist <- list()
support <- list()
configs <- list()

for (pr in priors) {
  cat("\nAnalyzing prior sensitivity for prior", pr, "\n")

  r <- load_run(pr, events = TRUE)
  key <- as.character(pr)

  # 8.1 Posterior distribution of the number of rate shifts
  x <- r$m$N_shifts
  q <- quantile(x, probs = c(0.025, 0.5, 0.975), names = FALSE)
  shift_counts <- table(x)

  dist[[key]] <- data.frame(
    prior = pr,
    N_shifts = as.integer(names(shift_counts)),
    probability = as.numeric(shift_counts) / length(x)
  )

  # 8.2 Posterior event-presence probabilities for all branches
  events <- r$events

  # Count each branch at most once within each posterior configuration
  presence <- unique(events[, c("generation", "edge")])
  n <- tabulate(presence$edge, nbins = nrow(phy$edge))

  support[[key]] <- data.frame(
    prior = pr,
    edge = seq_len(nrow(phy$edge)),
    child_node = phy$edge[, 2],
    parent_age = pa,
    child_age = ch,
    posterior_probability = n / nrow(r$m),
    published_shift = pub$shift_id[match(seq_len(nrow(phy$edge)), pub$edge)]
  )

  # 8.3 Extract the best-supported shift configuration
  ed <- BAMMtools::getEventData(
    phy,
    eventdata = find_file(r$dir, "events"),
    burnin = burn,
    nsamples = NULL
  )

  best <- BAMMtools::getBestShiftConfiguration(
    ed,
    expectedNumberOfShifts = pr,
    threshold = shift_threshold
  )

  # Exclude the root when identifying core shift-bearing branches
  nodes <- sort(setdiff(unique(best$eventData[[1]]$node), rn))
  configs[[key]] <- nodes

  saveRDS(best, file.path(out, paste0("best_prior_", pr, ".rds")))

  # 8.4 Summarize posterior shift counts and core configurations
  summ[[key]] <- data.frame(
    prior = pr,
    N_q025 = q[1],
    N_median = q[2],
    N_q975 = q[3],
    N_mode = as.numeric(names(shift_counts)[which.max(shift_counts)]),
    core_shifts = length(nodes),
    published_overlap = sum(pub$child_node %in% nodes),
    core_nodes = paste(nodes, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 9. Compare core shift configurations across prior settings
# ============================================================

jaccard_similarity <- function(x, y) {
  u <- union(x, y)

  if (length(u) == 0L) return(1)

  length(intersect(x, y)) / length(u)
}

# Compare each configuration with the prior-1 configuration
s <- do.call(rbind, summ)
rownames(s) <- NULL

s$Jaccard_to_prior1 <- vapply(configs, function(x) {
  jaccard_similarity(x, configs[["1"]])
}, numeric(1))

# Calculate pairwise Jaccard similarities
prior_pairs <- combn(priors, 2, simplify = FALSE)

jaccard_table <- do.call(rbind, lapply(prior_pairs, function(pair) {
  x <- configs[[as.character(pair[1])]]
  y <- configs[[as.character(pair[2])]]

  data.frame(
    prior_1 = pair[1],
    prior_2 = pair[2],
    shared_branches = length(intersect(x, y)),
    total_unique_branches = length(union(x, y)),
    Jaccard_similarity = jaccard_similarity(x, y)
  )
}))

# 10. Export posterior shift counts and branch support
shift_distribution <- do.call(rbind, dist)
branch_support <- do.call(rbind, support)

rownames(shift_distribution) <- NULL
rownames(branch_support) <- NULL

wc(s, "bamm_prior_sensitivity.csv")
wc(shift_distribution, "shift_count_posterior.csv")
wc(branch_support, "branch_support.csv")
wc(jaccard_table, "pairwise_jaccard_similarity.csv")

# 11. Extract posterior support for the nine reference branches
reference_support <- branch_support[!is.na(branch_support$published_shift), ]

reference_support <- reference_support[
  order(reference_support$published_shift, reference_support$prior),
]

rownames(reference_support) <- NULL

stopifnot(
  nrow(reference_support) == nrow(pub) * length(priors),
  all(reference_support$posterior_probability >= 0),
  all(reference_support$posterior_probability <= 1)
)

wc(reference_support, "reference_branch_support.csv")

# Format posterior event-presence probabilities by prior setting
support_wide <- reshape(
  reference_support[, c("published_shift", "prior", "posterior_probability")],
  idvar = "published_shift",
  timevar = "prior",
  direction = "wide"
)

names(support_wide) <- sub("^posterior_probability\\.", "prior_", names(support_wide))
support_wide <- support_wide[order(support_wide$published_shift), ]
rownames(support_wide) <- NULL

wc(support_wide, "Table_S7_branch_probabilities.csv")

# ============================================================
# 12. Report final results
# ============================================================

cat("\nPosterior shift counts and core configurations:\n")
print(s)

cat("\nPairwise Jaccard similarities:\n")
print(jaccard_table)

cat("\nPosterior event-presence probabilities for reference branches:\n")
print(support_wide)

cat("\nAnalysis completed successfully.\n")
cat("Output directory:", out, "\n")