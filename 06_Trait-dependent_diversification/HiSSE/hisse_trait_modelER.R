library(hisse)
library(parallel)
library(geiger)
library(ape)

# ============================================================
# 1. Input and output settings
# ============================================================

OUT_DIR <- "results_ER_ARD_comparison"

# Directory containing completed ARD fits
ARD_DIR <- "results_KopGeo_settings"

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

TREE <- "path/rutaceae_time.tre"

sampling.f.mapping <- list(
  thorn     = c(0.36, 0.42),
  Life_form = c(0.54, 0.34),
  fruit     = c(0.36, 0.34),
  leaves    = c(0.33, 0.38),
  Kop       = c(0.43, 0.32),
  Geo       = c(0.41, 0.35)
)

trait.files <- c(
  Kop       = "../data/Kop_tropical.csv",
  Geo       = "../data/Geo_tropical.csv",
  thorn     = "../data/thorn.csv",
  Life_form = "../data/Life_form.csv",
  fruit     = "../data/fruit.csv",
  leaves    = "../data/leaves.csv"
)

model.names <- c(
  "bisse_full",
  "bisse_null",
  "hisse_full",
  "hisse_cid2"
)

# Eight tasks per trait; run at most four at a time.
N_CORES <- 4L


# ============================================================
# 2. Construct transition matrices
# ============================================================

make_trans_matrix <- function(model.number, transition) {

  stopifnot(
    model.number %in% 1:4,
    transition %in% c("ER", "ARD")
  )

  # ----------------------------------------------------------
  # ARD-like: retain the transition-matrix settings in the supplied code.
  # ----------------------------------------------------------

  if (transition == "ARD") {

    if (model.number == 1) {

      trans.rate <- TransMatMakerHiSSE(
        hidden.traits = 0
      )

    } else if (model.number == 2) {

      trans.rate <- TransMatMaker.old(
        hidden.states = FALSE
      )

    } else if (model.number == 3) {

      trans.rate <- TransMatMakerHiSSE(
        hidden.traits = 1
      )

    } else {

      trans.rate <- TransMatMakerHiSSE(
        hidden.traits = 1,
        make.null = TRUE
      )
    }

    return(trans.rate)
  }

  # ----------------------------------------------------------
  # ER-like: constrain the two observed-state transition directions to equality.
  # ----------------------------------------------------------

  if (model.number %in% c(1, 2)) {

    trans.rate <- TransMatMakerHiSSE(
      hidden.traits = 0
    )

    # q01 = q10
    trans.rate[1, 2] <- 1
    trans.rate[2, 1] <- 1

  } else if (model.number == 3) {

    trans.rate <- TransMatMakerHiSSE(
      hidden.traits = 1
    )

    # State order: 0A, 1A, 0B, 1B.
    trans.rate[,] <- NA

    # Within hidden class A: q0A1A = q1A0A.
    trans.rate[1, 2] <- 1
    trans.rate[2, 1] <- 1

    # Within hidden class B: q0B1B = q1B0B.
    trans.rate[3, 4] <- 2
    trans.rate[4, 3] <- 2

    # Hidden-class transitions share one separate parameter.
    trans.rate[1, 3] <- 3
    trans.rate[3, 1] <- 3
    trans.rate[2, 4] <- 3
    trans.rate[4, 2] <- 3

  } else {

    trans.rate <- TransMatMakerHiSSE(
      hidden.traits = 1,
      make.null = TRUE
    )

    trans.rate[,] <- NA

    # Observed-state transitions are symmetric and shared across hidden classes A and B.
    trans.rate[1, 2] <- 1
    trans.rate[2, 1] <- 1
    trans.rate[3, 4] <- 1
    trans.rate[4, 3] <- 1

    # Hidden-class transitions share one separate parameter.
    trans.rate[1, 3] <- 2
    trans.rate[3, 1] <- 2
    trans.rate[2, 4] <- 2
    trans.rate[4, 2] <- 2
  }

  trans.rate
}


# ============================================================
# 3. Run eight models for each trait
# ============================================================

SimFunction <- function(Trait) {

  tree <- read.tree(TREE)

  stopifnot(Trait %in% names(trait.files))

  DD <- read.csv(
    trait.files[[Trait]],
    header = TRUE,
    stringsAsFactors = FALSE
  )

  stopifnot(
    "Species" %in% names(DD),
    ncol(DD) >= 2L
  )

  # Trait states are in the second column; remove missing observations.
  state <- trimws(as.character(DD[[2]]))
  keep <- !is.na(state) & state != ""

  n_missing_removed <- sum(!keep)

  DD <- DD[keep, , drop = FALSE]
  state <- state[keep]

  stopifnot(
    length(state) > 0L,
    all(state %in% c("0", "1")),
    !anyDuplicated(DD$Species)
  )

  DD[[2]] <- as.integer(state)
  row.names(DD) <- DD$Species

  tree_trait <- treedata(
    tree,
    DD,
    sort = TRUE,
    warnings = FALSE
  )

  phy <- tree_trait$phy

  # Order trait states explicitly by tree tips.
  aligned <- tree_trait$data
  idx <- match(
    phy$tip.label,
    rownames(aligned)
  )

  stopifnot(!anyNA(idx))

  state <- as.character(aligned[idx, 2])

  stopifnot(
    !anyNA(state),
    all(state %in% c("0", "1"))
  )

  sim.dat <- data.frame(
    Species = phy$tip.label,
    state = as.integer(state),
    stringsAsFactors = FALSE
  )

  sampling.f <- sampling.f.mapping[[Trait]]

  # Run only the four ER models here.
  jobs <- data.frame(
    model.number = 1:4,
    transition = rep("ER", 4),
    stringsAsFactors = FALSE
  )

  RunModel <- function(job.number) {

    model.number <- jobs$model.number[job.number]
    transition <- jobs$transition[job.number]
    model.name <- model.names[model.number]

    tryCatch({

      trans.rate <- make_trans_matrix(
        model.number,
        transition
      )

      if (model.number == 1) {

        hidden <- FALSE
        turnover <- c(1, 2)
        eps <- c(1, 1)

      } else if (model.number == 2) {

        hidden <- FALSE
        turnover <- c(1, 1)
        eps <- c(1, 1)

      } else if (model.number == 3) {

        hidden <- TRUE
        turnover <- c(1, 2, 3, 4)
        eps <- c(1, 1, 1, 1)

      } else {

        hidden <- TRUE
        turnover <- c(1, 1, 2, 2)
        eps <- c(1, 1, 1, 1)
      }

      cat(
        "\nTrait:", Trait,
        "Model:", model.name,
        "Transition:", transition,
        "\n"
      )

      print(trans.rate)

      hisse.fit <- hisse(
        phy,
        sim.dat,
        f = sampling.f,
        hidden.states = hidden,
        turnover = turnover,
        eps = eps,
        trans.rate = trans.rate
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
        trans.rate,
        transition,
        model.name,
        file = file.path(
          OUT_DIR,
          paste(
            Trait,
            model.number,
            transition,
            "Rsave",
            sep = "."
          )
        )
      )

      data.frame(
        trait = Trait,
        n_tips = Ntip(phy),
        n_missing_removed = n_missing_removed,
        model.number = model.number,
        model = model.name,
        transition = transition,
        n_transition_parameters = length(
          unique(trans.rate[!is.na(trans.rate) &
                              trans.rate > 0])
        ),
        logLik = hisse.fit$loglik,
        AIC = hisse.fit$AIC,
        AICc = hisse.fit$AICc,
        status = "completed",
        error = "",
        stringsAsFactors = FALSE
      )

    }, error = function(e) {

      data.frame(
        trait = Trait,
        n_tips = Ntip(phy),
        n_missing_removed = n_missing_removed,
        model.number = model.number,
        model = model.name,
        transition = transition,
        n_transition_parameters = NA_integer_,
        logLik = NA_real_,
        AIC = NA_real_,
        AICc = NA_real_,
        status = "failed",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      )
    })
  }

  # On Linux, run at most four tasks in parallel.
  out <- mclapply(
    seq_len(nrow(jobs)),
    RunModel,
    mc.cores = N_CORES,
    mc.set.seed = TRUE
  )

  tab <- do.call(rbind, out)

  write.csv(
    tab,
    file.path(
      OUT_DIR,
      paste0(Trait, "_run_summary.csv")
    ),
    row.names = FALSE
  )

  print(tab)
  invisible(tab)
}


# ============================================================
# 4. Run ER models only and load completed ARD fits
# ============================================================

RNGkind("L'Ecuyer-CMRG")
set.seed(20261110)

trait.names <- c(
  "Kop", "Geo", "thorn",
  "Life_form", "fruit", "leaves"
)

# ------------------------------------------------------------
# 4.1 Check that all 24 ARD fit files are available before fitting
# ------------------------------------------------------------

ard.files <- unlist(
  lapply(trait.names, function(tr) {
    file.path(
      ARD_DIR,
      paste(tr, 1:4, "Rsave", sep = ".")
    )
  }),
  use.names = FALSE
)

if (!all(file.exists(ard.files))) {
  stop(
    "The following ARD result files were not found:\n",
    paste(
      ard.files[!file.exists(ard.files)],
      collapse = "\n"
    )
  )
}

# ------------------------------------------------------------
# 4.2 Load existing ARD fits
# ------------------------------------------------------------

ard_results <- do.call(
  rbind,
  lapply(trait.names, function(tr) {

    do.call(
      rbind,
      lapply(1:4, function(m) {

        if (tr == "Life_form" && m == 4) {
          fit.file <- file.path(
            OUT_DIR,
            "Life_form_CID2_refit",
            "Life_form.4.ARD.best.Rsave"
          )
        } else {
          fit.file <- file.path(
            ARD_DIR,
            paste(tr, m, "Rsave", sep = ".")
          )
        }

        # Load into a separate environment to avoid overwriting current variables.
        fit.env <- new.env()
        load(fit.file, envir = fit.env)

        stopifnot(
          exists("hisse.fit", envir = fit.env, inherits = FALSE),
          exists("phy", envir = fit.env, inherits = FALSE)
        )

        fit <- fit.env$hisse.fit
        phy <- fit.env$phy

        stopifnot(
          inherits(fit, "hisse.fit"),
          length(fit$loglik) == 1L,
          is.finite(fit$loglik),
          length(fit$AICc) == 1L,
          is.finite(fit$AICc)
        )

        # Number of transition parameters corresponding to the supplied ARD code.
        n.trans <- c(2L, 2L, 5L, 3L)[m]

        data.frame(
          trait = tr,
          n_tips = Ntip(phy),
          n_missing_removed = NA_integer_,
          model.number = m,
          model = model.names[m],
          transition = "ARD",
          n_transition_parameters = n.trans,
          logLik = fit$loglik,
          AIC = fit$AIC,
          AICc = fit$AICc,
          status = "completed",
          error = "",
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

write.csv(
  ard_results,
  file.path(OUT_DIR, "ARD_existing_summary.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4.3 Run ER models only
# ------------------------------------------------------------

er_results <- lapply(
  trait.names,
  SimFunction
)

er_results <- do.call(rbind, er_results)
row.names(er_results) <- NULL

write.csv(
  er_results,
  file.path(OUT_DIR, "ER_run_summary.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. Combine ER fits with existing ARD fits
# ------------------------------------------------------------

all_results <- rbind(
  er_results,
  ard_results
)

row.names(all_results) <- NULL

write.csv(
  all_results,
  file.path(OUT_DIR, "all_run_summary.csv"),
  row.names = FALSE
)


# ============================================================
# 5. Calculate model-comparison results
# ============================================================

comparison <- all_results[
  all_results$status == "completed" &
    is.finite(all_results$AICc),
  ,
  drop = FALSE
]

if (nrow(comparison) > 0L) {

  # Compare all eight candidate models within each trait.
  comparison$delta_AICc_all <- ave(
    comparison$AICc,
    comparison$trait,
    FUN = function(x) x - min(x)
  )

  comparison$AICc_weight_all <- ave(
    comparison$delta_AICc_all,
    comparison$trait,
    FUN = function(x) {
      w <- exp(-x / 2)
      w / sum(w)
    }
  )

  # Compare the four diversification-model classes within each transition setting.
  comparison$delta_AICc_within_transition <- ave(
    comparison$AICc,
    comparison$trait,
    comparison$transition,
    FUN = function(x) x - min(x)
  )

  comparison$AICc_weight_within_transition <- ave(
    comparison$delta_AICc_within_transition,
    comparison$trait,
    comparison$transition,
    FUN = function(x) {
      w <- exp(-x / 2)
      w / sum(w)
    }
  )

  comparison <- comparison[
    order(
      comparison$trait,
      comparison$AICc
    ),
  ]

  write.csv(
    comparison,
    file.path(OUT_DIR, "model_comparison.csv"),
    row.names = FALSE
  )


  # ==========================================================
  # 6. Compare ER and ARD within each diversification-model class
  # ==========================================================

  er <- comparison[
    comparison$transition == "ER",
    c("trait", "model", "logLik", "AICc"),
    drop = FALSE
  ]

  ard <- comparison[
    comparison$transition == "ARD",
    c("trait", "model", "logLik", "AICc"),
    drop = FALSE
  ]

  transition_comparison <- merge(
    er,
    ard,
    by = c("trait", "model"),
    suffixes = c("_ER", "_ARD")
  )

  transition_comparison$AICc_ARD_minus_ER <-
    transition_comparison$AICc_ARD -
    transition_comparison$AICc_ER

  transition_comparison$preferred_transition <- ifelse(
    transition_comparison$AICc_ARD_minus_ER < 0,
    "ARD",
    ifelse(
      transition_comparison$AICc_ARD_minus_ER > 0,
      "ER",
      "tie"
    )
  )

  transition_comparison$absolute_delta_AICc <- abs(
    transition_comparison$AICc_ARD_minus_ER
  )

  transition_comparison$logLik_ARD_minus_ER <-
    transition_comparison$logLik_ARD -
    transition_comparison$logLik_ER

  write.csv(
    transition_comparison,
    file.path(
      OUT_DIR,
      "transition_constraint_comparison.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 7. Summarize the best diversification model under ER and ARD
  # ==========================================================

  assessment <- do.call(
    rbind,
    lapply(unique(comparison$trait), function(tr) {

      z <- comparison[
        comparison$trait == tr,
        ,
        drop = FALSE
      ]

      z.er <- z[z$transition == "ER", , drop = FALSE]
      z.ard <- z[z$transition == "ARD", , drop = FALSE]

      # Summarize only when all four models are available under both settings.
      if (nrow(z.er) != 4L || nrow(z.ard) != 4L) {
        return(NULL)
      }

      best.er <- z.er[which.min(z.er$AICc), ]
      best.ard <- z.ard[which.min(z.ard$AICc), ]
      best.all <- z[which.min(z$AICc), ]

      data.frame(
        trait = tr,
        best_model_ER = best.er$model,
        best_model_ARD = best.ard$model,
        best_model_changed =
          best.er$model != best.ard$model,
        best_AICc_ER = best.er$AICc,
        best_AICc_ARD = best.ard$AICc,
        best_overall_model = best.all$model,
        best_overall_transition = best.all$transition,
        best_overall_AICc = best.all$AICc,
        best_overall_weight = best.all$AICc_weight_all,
        stringsAsFactors = FALSE
      )
    })
  )

  if (!is.null(assessment)) {

    write.csv(
      assessment,
      file.path(
        OUT_DIR,
        "sensitivity_assessment.csv"
      ),
      row.names = FALSE
    )

    print(assessment)
  }

  print(transition_comparison)
}
