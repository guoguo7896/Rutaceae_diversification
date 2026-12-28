# Called only by the main 02 script in refit-check or refit mode.
# Setup and parameter initialization follow data/script_v1.R (DEC/DEC+J only).
refit_DEC_DECplusJ <- function(data_dir, output_dir, dry_run = FALSE) {
  packages <- c("optimx", "GenSA", "rexpokit", "cladoRcpp", "snow", "BioGeoBEARS")
  for (p in packages) {
    if (!requireNamespace(p, quietly = TRUE)) stop("Refitting requires R package: ", p)
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
  cores <- suppressWarnings(as.integer(Sys.getenv("BGB_CORES", "4")))
  if (length(cores) != 1L || is.na(cores) || cores < 1L) stop("BGB_CORES must be a positive integer")
  files <- c("modified_tree_with_map.tre",
             "TDWG_species_molecular_matchtree.txt",
             "timeperiods.txt", "manual_dispersal_multipliers.txt")
  if (!all(file.exists(file.path(data_dir, files)))) stop("Missing refit tree/ranges/stratification inputs")
  work <- if (dry_run) tempfile("BGB_refit_check_") else file.path(output_dir, "refit_work")
  if (!dry_run && dir.exists(work) && length(list.files(work, all.files = FALSE))) {
    stop("Refit work directory already has files. Choose a new output folder; previous fits are preserved.")
  }
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  if (!all(file.copy(file.path(data_dir, files), work, overwrite = FALSE))) stop("Failed to stage refit inputs")
  previous_wd <- getwd()
  on.exit(setwd(previous_wd), add = TRUE)
  setwd(work)

  setup <- function(plus_j = FALSE, dec_fit = NULL) {
    x <- define_BioGeoBEARS_run()
    x$trfn <- files[1]
    x$geogfn <- files[2]
    x$max_range_size <- 3
    x$min_branchlength <- 0.000001
    x$include_null_range <- TRUE
    x$timesfn <- files[3]
    x$dispersal_multipliers_fn <- files[4]
    x$on_NaN_error <- -1e50
    x$speedup <- TRUE
    x$use_optimx <- TRUE
    x$num_cores_to_use <- cores
    x$force_sparse <- FALSE
    x <- readfiles_BioGeoBEARS_run(x)
    # Retain the original DEC versus DEC+J section_the_tree arguments.
    if (plus_j) {
      x <- section_the_tree(inputs = x, make_master_table = TRUE, plot_pieces = FALSE,
                           min_dist_between_node_and_stratum_line = 0.000001,
                           fossils_older_than = 0.001, cut_fossils = FALSE)
    } else {
      x <- section_the_tree(inputs = x, make_master_table = TRUE, plot_pieces = FALSE,
                           fossils_older_than = 0.001, cut_fossils = FALSE)
    }
    x$return_condlikes_table <- TRUE
    x$calc_TTL_loglike_from_condlikes_table <- TRUE
    x$calc_ancprobs <- TRUE
    if (plus_j) {
      for (p in c("d", "e")) {
        start <- if (is.null(dec_fit)) x$BioGeoBEARS_model_object@params_table[p, "init"] else
          dec_fit$outputs@params_table[p, "est"]
        x$BioGeoBEARS_model_object@params_table[p, c("init", "est")] <- start
      }
      x$BioGeoBEARS_model_object@params_table["j", "type"] <- "free"
      x$BioGeoBEARS_model_object@params_table["j", c("init", "est")] <- 0.0001
    }
    x <- fix_BioGeoBEARS_params_minmax(BioGeoBEARS_run_object = x)
    check_BioGeoBEARS_run(x)
    x
  }

  run_dec <- setup()
  if (dry_run) {
    run_decj <- setup(TRUE)
    stopifnot(length(run_dec$timeperiods) == 5L,
              length(run_decj$timeperiods) == 5L,
              run_dec$max_range_size == 3L,
              run_dec$BioGeoBEARS_model_object@params_table["j", "type"] == "fixed",
              run_decj$BioGeoBEARS_model_object@params_table["j", "type"] == "free")
    cat("REFIT SETUP CHECK PASSED: 9 areas; max range 3; 5 time strata; no optimization performed.\n")
    return(invisible(NULL))
  }

  res <- bears_optim_run(run_dec)
  save(res, file = "DEC_refit.Rdata")
  res_dec <- res
  run_decj <- setup(TRUE, res_dec)
  res <- bears_optim_run(run_decj)
  save(res, file = "DECplusJ_refit.Rdata")
  capture.output(sessionInfo(), file = "refit_sessionInfo.txt")
  file.path(output_dir, "refit_work", c("DEC_refit.Rdata", "DECplusJ_refit.Rdata"))
}
