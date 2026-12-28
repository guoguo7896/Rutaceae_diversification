library(hisse)
library(parallel)
library(geiger)
library(ape)

# Save outputs from this run separately.
OUT_DIR <- "results_KopGeo_settings"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SimFunction <- function(Trait) {
  tree <- read.tree("path/rutaceae_time.tre")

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

  stopifnot(Trait %in% names(trait.files))

  DD <- read.csv(
    trait.files[[Trait]],
    header = TRUE,
    stringsAsFactors = FALSE
  )

  stopifnot("Species" %in% names(DD), ncol(DD) >= 2L)

  # Trait states are in the second column; remove missing observations.
  state <- trimws(as.character(DD[[2]]))
  keep <- !is.na(state) & state != ""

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
    tree, DD,
    sort = TRUE,
    warnings = FALSE
  )

  phy <- tree_trait$phy

  # Align matched species explicitly to tree-tip order.
  aligned <- tree_trait$data
  idx <- match(phy$tip.label, rownames(aligned))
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

  RunModel <- function(model.number, sampling.f) {
    if (model.number == 1) {
      # BiSSE full: use the original Kop/Geo settings.
      trans.rate <- TransMatMakerHiSSE(hidden.traits = 0)

      hidden <- FALSE
      turnover <- c(1, 2)
      eps <- c(1, 1)

    } else if (model.number == 2) {
      # BiSSE null: share diversification parameters and estimate transition directions separately.
      trans.rate <- TransMatMaker.old(hidden.states = FALSE)

      hidden <- FALSE
      turnover <- c(1, 1)
      eps <- c(1, 1)

    } else if (model.number == 3) {
      # HiSSE full: use the original Kop/Geo settings.
      trans.rate <- TransMatMakerHiSSE(hidden.traits = 1)

      hidden <- TRUE
      turnover <- c(1, 2, 3, 4)
      eps <- c(1, 1, 1, 1)

    } else if (model.number == 4) {
      # CID-2: use the original Kop/Geo make.null settings.
      trans.rate <- TransMatMakerHiSSE(
        hidden.traits = 1,
        make.null = TRUE
      )

      hidden <- TRUE
      turnover <- c(1, 1, 2, 2)
      eps <- c(1, 1, 1, 1)

    } else {
      stop("Unknown model.number")
    }

    cat("\nTrait:", Trait, "Model:", model.number, "\n")
    print(trans.rate)

    tryCatch({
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
        is.finite(hisse.fit$loglik)
      )

      save(
        phy,
        hisse.fit,
        file = file.path(
          OUT_DIR,
          paste(Trait, model.number, "Rsave", sep = ".")
        )
      )

      data.frame(
        trait = Trait,
        model.number = model.number,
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
        model.number = model.number,
        logLik = NA_real_,
        AIC = NA_real_,
        AICc = NA_real_,
        status = "failed",
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      )
    })
  }

  # On Linux, fit the four models for each trait in parallel.
  out <- mclapply(
    1:4,
    RunModel,
    sampling.f = sampling.f,
    mc.cores = 4,
    mc.set.seed = TRUE
  )

  tab <- do.call(rbind, out)

  write.csv(
    tab,
    file.path(OUT_DIR, paste0(Trait, "_run_summary.csv")),
    row.names = FALSE
  )

  print(tab)
  invisible(tab)
}

RNGkind("L'Ecuyer-CMRG")
set.seed(20261110)

all_results <- lapply(
  c("Kop", "Geo", "thorn", "Life_form", "fruit", "leaves"),
  SimFunction
)

all_results <- do.call(rbind, all_results)

write.csv(
  all_results,
  file.path(OUT_DIR, "all_run_summary.csv"),
  row.names = FALSE
)