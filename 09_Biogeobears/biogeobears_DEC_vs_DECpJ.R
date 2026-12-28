# BioGeoBEARS sensitivity analysis: effect of adding founder-event parameter +J.
#
# Default 'run' reads completed DEC and DEC+J objects. Explicit 'refit' reruns
# both models using the setup in data/script_v1.R, then compares the new fits.
# It compares ancestral-range reconstructions at all internal nodes, and
# reports the crown node and the nine Table S6 BAMM shift-bearing clades as
# focal subsets. BAMM is used only to identify those nine focal clades; no BAMM
# rates or posterior results enter the DEC-vs-DEC+J comparison.
#

options(stringsAsFactors = FALSE, warn = 1)
# Some Windows shells inherit an unsupported C.UTF-8 locale, leaving R in C.
# Restore the machine's native character locale before resolving Chinese paths.
if (.Platform$OS.type == "windows") invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "")))
suppressPackageStartupMessages(library(ape))

script_flag <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_flag) != 1L) stop("Cannot determine the script location")
script_file <- sub("^--file=", "", script_flag)
script_dir <- dirname(script_file)
if (.Platform$OS.type == "windows") {
  if (!grepl("^[A-Za-z]:", script_dir)) script_dir <- file.path(getwd(), script_dir)
  script_dir <- shortPathName(script_dir)
}
# Keep file operations relative after entering the project. This avoids R's
# native-encoding conversion of absolute Chinese paths on Windows.
setwd(file.path(script_dir, "path/"))
BASE <- "BioGeoBEARS"
DATA <- file.path(BASE, "data")
RESULTS <- file.path(BASE, "results")
args <- commandArgs(TRUE)
mode <- if (length(args)) args[1] else "run"
if (!mode %in% c("check", "run", "refit-check", "refit")) {
  stop("Mode must be check, run, refit-check, or refit")
}
# Optional output subfolder, always inside BioGeoBEARS. No arbitrary paths.
output_name <- if (length(args) >= 2L) args[2] else if (mode == "refit") "results_refit" else "results"
if (!grepl("^[A-Za-z0-9_-]+$", output_name) || output_name %in% c("data", "scripts", "originals", "backups")) {
  stop("Output must be a simple new folder name inside BioGeoBEARS")
}
RESULTS <- file.path(BASE, output_name)
fit_source <- "existing_saved_fits"

inputs <- c(
  DEC = "Citrus_DEC_M0_unconstrained_v1.Rdata",
  DECplusJ = "Citrus_DEC+J_M0_unconstrained_v1.Rdata",
  biogeo_tree = "modified_tree_with_map.tre",
  aic_table = "restable_AIC_rellike.txt",
  aicc_table = "restable_AICc_rellike.txt",
  shifts = "shifts.csv",
  bamm_tree = "BAMM_tree_Table_S5_reference.tre"
)
input_paths <- setNames(file.path(DATA, unname(inputs)), names(inputs))
missing <- input_paths[!file.exists(input_paths)]
if (length(missing)) stop("Missing input file(s):\n", paste(missing, collapse = "\n"))
if (mode %in% c("refit-check", "refit")) {
  source(file.path(BASE, "scripts", "refit_DEC_DECplusJ.R"), local = TRUE)
  fit_paths <- refit_DEC_DECplusJ(DATA, RESULTS, dry_run = mode == "refit-check")
  if (mode == "refit-check") quit(save = "no", status = 0)
  input_paths[c("DEC", "DECplusJ")] <- fit_paths
  fit_source <- "new_refit"
}

write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = FALSE, na = "")
}

normalize_tip <- function(x) {
  x <- sub("^(Aurantioideae|Zanthoxyloideae|Rutoideae|Amyridoideae|Cneoroideae|Haplophylloideae)_", "", x)
  gsub("-", "", x, fixed = TRUE)
}

node_ages <- function(tree) {
  out <- numeric(Ntip(tree) + tree$Nnode)
  bt <- branching.times(tree)
  out[as.integer(names(bt))] <- as.numeric(bt)
  out
}

descendant_tips <- function(tree, node) {
  if (node <= Ntip(tree)) return(tree$tip.label[node])
  extract.clade(tree, node)$tip.label
}

load_biogeobears_result <- function(path) {
  e <- new.env(parent = emptyenv())
  loaded <- load(path, envir = e)
  if ("res" %in% loaded) return(e$res)
  candidates <- loaded[vapply(loaded, function(nm) {
    x <- e[[nm]]
    is.list(x) && !is.null(x$ML_marginal_prob_each_state_at_branch_top_AT_node)
  }, logical(1))]
  if (length(candidates) != 1L) stop("Could not identify one BioGeoBEARS result object in ", path)
  e[[candidates]]
}

state_metadata <- function(res) {
  states <- res$inputs$all_geog_states_list_usually_inferred_from_areas_maxareas
  n_areas <- vapply(states, function(s) if (!length(s) || all(is.na(s))) 0L else length(s), integer(1))
  range <- vapply(states, function(s) {
    if (!length(s) || all(is.na(s))) "NULL" else paste(LETTERS[s + 1L], collapse = "")
  }, character(1))
  stopifnot(!anyDuplicated(range))
  data.frame(state_index = seq_along(states), range = range, n_areas = n_areas)
}

extract_model <- function(model, path, tree) {
  res <- load_biogeobears_result(path)
  prob <- res$ML_marginal_prob_each_state_at_branch_top_AT_node
  meta <- state_metadata(res)
  n_tip <- Ntip(tree)
  internal <- seq.int(n_tip + 1L, n_tip + tree$Nnode)
  master <- res$inputs$master_table
  stopifnot(
    nrow(prob) == n_tip + tree$Nnode,
    ncol(prob) == nrow(meta),
    all(is.finite(prob)),
    min(prob) >= -1e-10,
    max(prob) <= 1 + 1e-10,
    max(abs(rowSums(prob) - 1)) < 1e-7,
    identical(as.character(master$label[seq_len(n_tip)]), tree$tip.label),
    all(master$node[seq_len(n_tip)] == seq_len(n_tip))
  )
  p <- prob[internal, , drop = FALSE]
  colnames(p) <- meta$range
  j <- max.col(p, ties.method = "first")
  maxp <- p[cbind(seq_len(nrow(p)), j)]
  table <- data.frame(
    node = internal,
    age_Ma = node_ages(tree)[internal],
    MAP_range = meta$range[j],
    MAP_n_areas = meta$n_areas[j],
    MAP_probability = maxp,
    MAP_tie_count = rowSums(abs(p - maxp) < 1e-12),
    expected_n_areas = as.numeric(p %*% meta$n_areas),
    probability_NULL = rowSums(p[, meta$n_areas == 0L, drop = FALSE]),
    probability_single_area = rowSums(p[, meta$n_areas == 1L, drop = FALSE]),
    probability_multiple_areas = rowSums(p[, meta$n_areas >= 2L, drop = FALSE])
  )
  list(model = model, result = res, probability = p, metadata = meta, node_table = table)
}

biogeo_tree <- read.tree(input_paths[["biogeo_tree"]])
stopifnot(
  !anyDuplicated(biogeo_tree$tip.label),
  is.rooted(biogeo_tree),
  is.binary(biogeo_tree),
  is.ultrametric(biogeo_tree),
  all(biogeo_tree$edge.length > 0)
)

dec <- extract_model("DEC", input_paths[["DEC"]], biogeo_tree)
decj <- extract_model("DEC+J", input_paths[["DECplusJ"]], biogeo_tree)
stopifnot(setequal(dec$metadata$range, decj$metadata$range))
decj_order <- match(dec$metadata$range, decj$metadata$range)
decj_probability <- decj$probability[, decj_order, drop = FALSE]
stopifnot(identical(dec$node_table$node, decj$node_table$node))

all_nodes <- data.frame(
  node = dec$node_table$node,
  age_Ma = dec$node_table$age_Ma,
  DEC_MAP_range = dec$node_table$MAP_range,
  DEC_MAP_n_areas = dec$node_table$MAP_n_areas,
  DEC_MAP_probability = dec$node_table$MAP_probability,
  DECplusJ_MAP_range = decj$node_table$MAP_range,
  DECplusJ_MAP_n_areas = decj$node_table$MAP_n_areas,
  DECplusJ_MAP_probability = decj$node_table$MAP_probability,
  MAP_range_different = dec$node_table$MAP_range != decj$node_table$MAP_range,
  MAP_breadth_different = dec$node_table$MAP_n_areas != decj$node_table$MAP_n_areas,
  total_variation_distance = rowSums(abs(dec$probability - decj_probability)) / 2,
  DEC_expected_n_areas = dec$node_table$expected_n_areas,
  DECplusJ_expected_n_areas = decj$node_table$expected_n_areas,
  expected_n_areas_difference = decj$node_table$expected_n_areas - dec$node_table$expected_n_areas,
  DEC_MAP_ties = dec$node_table$MAP_tie_count,
  DECplusJ_MAP_ties = decj$node_table$MAP_tie_count
)

# Map the nine BAMM shift-bearing clades to the BioGeoBEARS tree.
# Node numbers are never transferred directly between trees.
shifts <- read.csv(input_paths[["shifts"]], check.names = FALSE)
required_shift_columns <- c("shift_id", "lineage", "parent_age", "child_age", "shift_age")
stopifnot(nrow(shifts) == 9L, all(required_shift_columns %in% names(shifts)), !anyDuplicated(shifts$shift_id))
bamm_tree <- reorder.phylo(read.tree(input_paths[["bamm_tree"]]), "cladewise")
stopifnot(!anyDuplicated(bamm_tree$tip.label), is.rooted(bamm_tree), is.binary(bamm_tree), is.ultrametric(bamm_tree))
stopifnot(!anyDuplicated(normalize_tip(bamm_tree$tip.label)),
          !anyDuplicated(normalize_tip(biogeo_tree$tip.label)))
bamm_age <- node_ages(bamm_tree)
edge_parent_age <- bamm_age[bamm_tree$edge[, 1]]
edge_child_age <- bamm_age[bamm_tree$edge[, 2]]
age_tolerance <- 0.03

mapping <- do.call(rbind, lapply(seq_len(nrow(shifts)), function(i) {
  z <- shifts[i, ]
  candidate <- which(
    abs(edge_parent_age - z$parent_age) <= age_tolerance &
    abs(edge_child_age - z$child_age) <= age_tolerance
  )
  if (length(candidate) != 1L) {
    stop("Shift ", z$shift_id, " has ", length(candidate),
         " candidate BAMM branches; inspect tree/Table S6 ages")
  }
  edge <- candidate
  child <- bamm_tree$edge[edge, 2]
  tips_original <- descendant_tips(bamm_tree, child)
  if (!all(grepl(paste0("^", z$lineage, "_"), tips_original))) {
    stop("Shift ", z$shift_id, " age-matched branch is inconsistent with lineage ", z$lineage)
  }
  tips <- normalize_tip(tips_original)
  bio_labels <- normalize_tip(biogeo_tree$tip.label)
  if (!all(tips %in% bio_labels)) stop("Shift ", z$shift_id, " has tips absent from BioGeoBEARS tree")
  bio_tips <- biogeo_tree$tip.label[match(tips, bio_labels)]
  bio_node <- if (length(bio_tips) == 1L) match(bio_tips, biogeo_tree$tip.label) else getMRCA(biogeo_tree, bio_tips)
  if (is.na(bio_node) || bio_node <= Ntip(biogeo_tree)) {
    stop("Shift ", z$shift_id, " did not map to an internal BioGeoBEARS node")
  }
  if (!setequal(normalize_tip(descendant_tips(biogeo_tree, bio_node)), tips)) {
    stop("Shift ", z$shift_id, " MRCA contains extra taxa: clade mapping is not exact")
  }
  bio_parent <- biogeo_tree$edge[match(bio_node, biogeo_tree$edge[, 2]), 1]
  if (is.na(bio_parent)) stop("No parent branch for shift ", z$shift_id)
  data.frame(
    shift_id = z$shift_id,
    lineage = z$lineage,
    published_parent_age_Ma = z$parent_age,
    published_child_age_Ma = z$child_age,
    published_shift_age_Ma = z$shift_age,
    BAMM_edge = edge,
    BAMM_parent_node = bamm_tree$edge[edge, 1],
    BAMM_child_node = child,
    BAMM_tree_parent_age_Ma = edge_parent_age[edge],
    BAMM_tree_child_age_Ma = edge_child_age[edge],
    n_descendant_tips = length(tips),
    BioGeoBEARS_node = bio_node,
    BioGeoBEARS_parent_node = bio_parent,
    BioGeoBEARS_node_age_Ma = node_ages(biogeo_tree)[bio_node]
  )
}))
stopifnot(nrow(mapping) == 9L, !anyDuplicated(mapping$shift_id))

key_nodes <- merge(mapping, all_nodes, by.x = "BioGeoBEARS_node", by.y = "node", all.x = TRUE, sort = FALSE)
key_nodes <- key_nodes[match(shifts$shift_id, key_nodes$shift_id), ]
stopifnot(nrow(key_nodes) == 9L, !anyNA(key_nodes$DEC_MAP_range), !anyNA(key_nodes$DECplusJ_MAP_range))

crown_node <- Ntip(biogeo_tree) + 1L
crown <- all_nodes[all_nodes$node == crown_node, , drop = FALSE]
stopifnot(nrow(crown) == 1L)

aic <- read.delim(input_paths[["aic_table"]], row.names = 1, check.names = FALSE)
aicc <- read.delim(input_paths[["aicc_table"]], row.names = 1, check.names = FALSE)
stopifnot(all(c("DEC", "DEC+J") %in% rownames(aic)), all(c("DEC", "DEC+J") %in% rownames(aicc)))
comparison <- data.frame(
  model = c("DEC", "DEC+J"),
  LnL = aic[c("DEC", "DEC+J"), "LnL"],
  numparams = aic[c("DEC", "DEC+J"), "numparams"],
  d = aic[c("DEC", "DEC+J"), "d"],
  e = aic[c("DEC", "DEC+J"), "e"],
  j = aic[c("DEC", "DEC+J"), "j"],
  AIC = aic[c("DEC", "DEC+J"), "AIC"],
  AIC_weight = aic[c("DEC", "DEC+J"), "AIC_wt"],
  AICc = aicc[c("DEC", "DEC+J"), "AICc"],
  AICc_weight = aicc[c("DEC", "DEC+J"), "AICc_wt"]
)
comparison$delta_AICc <- comparison$AICc - min(comparison$AICc)

# Estimate table always comes from the SAME objects as the reconstructions.
# Original six-model tables are retained only as an audit of the saved fits.
original_comparison <- comparison
from_fit <- function(x) {
  pt <- x$result$outputs@params_table
  k <- sum(pt$type == "free")
  ll <- as.numeric(x$result$total_loglikelihood)
  n <- Ntip(biogeo_tree)
  aic <- -2 * ll + 2 * k
  data.frame(model = x$model, LnL = ll, numparams = k,
             d = pt["d", "est"], e = pt["e", "est"], j = pt["j", "est"],
             n_for_AICc = n, AIC = aic, AICc = aic + 2 * k * (k + 1) / (n - k - 1))
}
comparison <- rbind(from_fit(dec), from_fit(decj))
comparison$delta_AIC <- comparison$AIC - min(comparison$AIC)
comparison$delta_AICc <- comparison$AICc - min(comparison$AICc)
comparison$AIC_weight <- exp(-comparison$delta_AIC / 2) / sum(exp(-comparison$delta_AIC / 2))
comparison$AICc_weight <- exp(-comparison$delta_AICc / 2) / sum(exp(-comparison$delta_AICc / 2))
comparison$fit_source <- fit_source
if (fit_source == "existing_saved_fits") {
  for (field in c("LnL", "d", "e", "j", "AIC", "AICc")) {
    if (max(abs(comparison[[field]] - original_comparison[[field]])) > 1e-6) {
      stop("Saved fits disagree with original model table: ", field)
    }
  }
}

# Compare parent and child NODE states on each focal branch. These endpoints
# describe a range-change interpretation, not stochastic dispersal-event counts.
parent_rows <- all_nodes[match(mapping$BioGeoBEARS_parent_node, all_nodes$node), ]
branch_comparison <- data.frame(
  shift_id = mapping$shift_id, lineage = mapping$lineage,
  parent_node = mapping$BioGeoBEARS_parent_node, child_node = mapping$BioGeoBEARS_node,
  parent_age_Ma = parent_rows$age_Ma, child_age_Ma = key_nodes$age_Ma,
  DEC_parent_range = parent_rows$DEC_MAP_range, DEC_child_range = key_nodes$DEC_MAP_range,
  DECplusJ_parent_range = parent_rows$DECplusJ_MAP_range,
  DECplusJ_child_range = key_nodes$DECplusJ_MAP_range,
  DEC_parent_probability = parent_rows$DEC_MAP_probability,
  DEC_child_probability = key_nodes$DEC_MAP_probability,
  DECplusJ_parent_probability = parent_rows$DECplusJ_MAP_probability,
  DECplusJ_child_probability = key_nodes$DECplusJ_MAP_probability
)
branch_comparison$endpoint_interpretation_different <- with(branch_comparison,
  DEC_parent_range != DECplusJ_parent_range | DEC_child_range != DECplusJ_child_range)

summary <- data.frame(
  n_internal_nodes = nrow(all_nodes),
  n_MAP_range_different = sum(all_nodes$MAP_range_different),
  proportion_MAP_range_different = mean(all_nodes$MAP_range_different),
  n_MAP_breadth_different = sum(all_nodes$MAP_breadth_different),
  median_total_variation_distance = median(all_nodes$total_variation_distance),
  q95_total_variation_distance = unname(quantile(all_nodes$total_variation_distance, 0.95)),
  max_total_variation_distance = max(all_nodes$total_variation_distance),
  n_published_key_nodes = nrow(key_nodes),
  n_published_key_nodes_MAP_different = sum(key_nodes$MAP_range_different)
)

cat("Input/model checks passed.\n")
cat("Internal nodes:", nrow(all_nodes), "\n")
cat("MAP ranges changed:", sum(all_nodes$MAP_range_different), "\n")
cat("Published key nodes changed:", sum(key_nodes$MAP_range_different), "of 9\n")
print(comparison)

if (mode == "check") {
  cat("CHECK PASSED; no output files written.\n")
  quit(save = "no", status = 0)
}

dir.create(RESULTS, recursive = TRUE, showWarnings = FALSE)
write_csv(comparison, file.path(RESULTS, "DEC_vs_DECplusJ_model_comparison.csv"))
write_csv(data.frame(dec$metadata, probability_column = paste0("P_", dec$metadata$range)),
          file.path(RESULTS, "ancestral_range_state_dictionary.csv"))

dec_prob <- dec$probability
decj_prob <- decj_probability
colnames(dec_prob) <- paste0("P_", colnames(dec_prob))
colnames(decj_prob) <- paste0("P_", colnames(decj_prob))
write_csv(cbind(dec$node_table, dec_prob), file.path(RESULTS, "DEC_node_probabilities.csv"))
write_csv(cbind(decj$node_table, decj_prob), file.path(RESULTS, "DECplusJ_node_probabilities.csv"))
write_csv(all_nodes, file.path(RESULTS, "ancestral_range_diff.csv"))
write_csv(crown, file.path(RESULTS, "crown_node_diff.csv"))
write_csv(mapping, file.path(RESULTS, "Table_S5_branch_mapping_audit.csv"))
write_csv(key_nodes, file.path(RESULTS, "published_key_nodes_diff.csv"))
write_csv(summary, file.path(RESULTS, "summary.csv"))
write_csv(branch_comparison, file.path(RESULTS, "published_key_branches_range_comparison.csv"))
write_csv(original_comparison, file.path(RESULTS, "original_S11_model_table_audit.csv"))
write_csv(data.frame(input = names(input_paths), path = unname(input_paths),
                     md5 = unname(tools::md5sum(input_paths))),
          file.path(RESULTS, "input_manifest.csv"))
res_DEC <- dec$result
res_DECpJ <- decj$result
recon_DEC <- dec$probability
recon_DECpJ <- decj_probability
save(res_DEC, res_DECpJ, recon_DEC, recon_DECpJ, all_nodes, crown, key_nodes,
     branch_comparison, comparison, mapping,
     file = file.path(RESULTS, "biogeobears_DEC_vs_DECpJ.Rsave"))
capture.output(sessionInfo(), file = file.path(RESULTS, "sessionInfo.txt"))

report <- c(
  "# DEC versus DEC+J: manuscript reporting notes", "",
  paste("Fit source:", fit_source),
  sprintf("DEC+J j = %.8f. Delta AICc (DEC minus DEC+J) = %.6f.",
          comparison$j[2], comparison$AICc[1] - comparison$AICc[2]),
  sprintf("MAP ranges differ at %d of %d internal nodes and %d of 9 focal child nodes.",
          sum(all_nodes$MAP_range_different), nrow(all_nodes), sum(key_nodes$MAP_range_different)),
  sprintf("Crown age: %.6f Ma; DEC: %s (P=%.4f); DEC+J: %s (P=%.4f).",
          crown$age_Ma, crown$DEC_MAP_range, crown$DEC_MAP_probability,
          crown$DECplusJ_MAP_range, crown$DECplusJ_MAP_probability), "",
  "Present both model reconstructions wherever they differ; do not state that all key nodes agree.",
  "published_key_branches_range_comparison.csv compares parent/child node MAP ranges and probabilities.",
  "Node endpoints do not identify the number, timing, or mechanism of actual dispersal events.",
  "No biogeographic stochastic mapping was requested/implemented by the original nodal comparison scaffold.",
  "AIC/AICc weights here are normalized over DEC and DEC+J only; AICc uses n = tree tips.", "",
  "Biological discussion requested by original section 8(c): discuss fleshy fruits and bird-mediated",
  "long-distance dispersal using independent trait/dispersal evidence and verified references.",
  "The j estimate is a model parameter, not a probability or direct proof of bird dispersal.",
  "Original section 8(d) requests the +J methodological caveat. Present DEC as a sensitivity comparison,",
  "discuss model assumptions and uncertainty, and verify the exact caveat and bibliographic source",
  "before submission. This script does not treat the scaffold's Matzke (2014, MESE) attribution",
  "or its over-wide-range assertion as a verified literature conclusion."
)
writeLines(report, file.path(RESULTS, "manuscript_reporting_notes.md"))
cat("DEC vs DEC+J sensitivity analysis completed. Fit source:", fit_source, "\n")
