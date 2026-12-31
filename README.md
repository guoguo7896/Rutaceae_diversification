# Opportunity is conditional: trait, climate and range effects on diversification in a species-rich angiosperm family

This repository contains the molecular alignments, phylogenetic trees, trait and range data, model configurations and analysis scripts for the Rutaceae study. The main dated tree includes 764 species.
# 
# ![Diversification of Rutaceae](./bestShift_for_plot_RdYlBu_threshold0.25.png){width=85%}

<p align="center">
  <img src="./bestShift_for_plot_RdYlBu_threshold0.25.png" alt="Diversification of Rutaceae" width="85%">
</p>


*If you found this repository useful, please cite our work and/or this repo:*

*_Liguo Zhang_* et al. (2027). Opportunity is conditional: trait, climate and range effects on diversification in a species-rich angiosperm family.


## Getting started

Choose a workflow by its output. Directory numbers group related analyses. Several workflows share inputs and can be run independently.

| Goal | Where to start | Required inputs |
|---|---|---|
| Inspect the phylogeny or dating replicates | [01](01_Phylogenetic_reconstruction/), [03](03_divergence_time/), [dated_500.tre](04_diversification/Pybus_gamma/dated_500.tre) | Alignments, ML trees and calibration settings |
| Extract environmental data and reconstruct climatic niches | [02](02_Environment_factors_extract/) → [08](08_Ancestral_climatic_niche_reconstruction/) or [BAMM_nich](04_diversification/BAMM_nich/) | Occurrences, environmental layers and dated tree |
| Assess diversification shifts and trait transitions | [BAMM](04_diversification/BAMM/) and [05](05_Trait_evolution/) | BAMM posterior files and saved stochastic character maps |
| Reconstruct tip rates for Fig. 3c | [HiSSE](06_Trait-dependent_diversification/HiSSE/) | Selected model fits and matching trait data |
| Compare trait and range effects | [MuHiSSE](06_Trait-dependent_diversification/MuHiSSE_trait_range_breadth/) | Joint states, sampling information and dated tree |
| Fit time and environmental models | [07](07_Environment-dependent_diversification/) | Dated tree and prepared environmental time series |
| Generate Figs. 5–6 and Table S18 | [09](09_Biogeobears/) | One set of 1,000 DEC+J maps, matching fit and regional polygons |

Before running a script, replace `path/` and `/path` placeholders, check its working directory and review relative `source()` calls. Keep the tree, tip labels, sampling fractions and model objects together for each analysis. Supply external occurrence downloads, environmental rasters, spatial layers and saved model outputs as indicated below. Run examples from the directory specified for each workflow.

## Repository structure

```text
Rutaceae_diversification/
├── 01_Phylogenetic_reconstruction/
│   ├── gene/
│   └── tree/
├── 02_Environment_factors_extract/
├── 03_divergence_time/
├── 04_diversification/
│   ├── BAMM/
│   ├── BAMM_nich/
│   ├── ClaDS/
│   ├── DDD/
│   └── Pybus_gamma/
├── 05_Trait_evolution/
├── 06_Trait-dependent_diversification/
│   ├── data/
│   ├── HiSSE/
│   └── MuHiSSE_trait_range_breadth/
├── 07_Environment-dependent_diversification/
├── 08_Ancestral_climatic_niche_reconstruction/
└── 09_Biogeobears/
```

## Software and dependencies

The manuscript analyses used RAxML v8.2.12, treePL v1.0, BAMM v2.5.0, Julia v1.11.5 with PANDA v0.0.8, hisse v2.1.13, DDD v5.2.5, RPANDA v2.4 and BioGeoBEARS v1.1.3. These are analysis versions, not a guarantee of compatibility with other releases. The DDD workflow explicitly checks its package version.

| Component | Software or R packages |
|---|---|
| Sequence preparation and phylogenetic inference | PyPHLAWD, MAFFT, trimAl, Phyx, RAxML |
| Divergence-time estimation | RAxML, Phyx (`pxrr`), treePL, TreeAnnotator; Bash and Unix utilities |
| Trees, traits and ancestral reconstruction | `ape`, `phytools`, `geiger`, `igraph` |
| Occurrence and environmental data | `rgbif`, `ridigbio`, `taxize`, `gatoRs`, `rWCVP`, `CoordinateCleaner`, `raster`, `sf`, `RANN` |
| BAMM | BAMM executable, `BAMMtools`, `coda` |
| ClaDS | Julia, `PANDA`, `Serialization` |
| Diversity dependence | `DDD`, `ape` |
| HiSSE and MuHiSSE | `hisse`, `ape`, `geiger`, `parallel`, `nloptr` |
| Environment-dependent diversification | `RPANDA`, `picante`, `pspline`, and the supplied local helper functions |
| Regionalization and historical biogeography | `bioregion`, `sf`, `BioGeoBEARS`, `optimx`, `GenSA`, `rexpokit`, `cladoRcpp`, `snow` |
| Data processing and plotting | `dplyr`, `tidyr`, `ggplot2`, `data.table`, `readr`, `rio`, `readxl`, `purrr`, `magrittr`, `maps` |

Individual scripts may load additional packages. The dating workflow uses Bash. Fork-based parallel settings in the HiSSE scripts require a Unix-like environment. `ClaDS_run.jl` runs directly in Julia.

## Shared trees and trait data

| File | Role |
|---|---|
| [rutaceae_time.tre](05_Trait_evolution/rutaceae_time.tre) | Dated 764-species tree used for trait analyses, environmental PCA, ancestral climatic reconstruction, HiSSE and MuHiSSE |
| [modified_tree_with_map.tre](04_diversification/BAMM/modified_tree_with_map.tre) | Tree used with BAMM and other diversification or biogeographic workflows; use the tree corresponding to each saved analysis |
| [species_traits.csv](06_Trait-dependent_diversification/data/species_traits.csv) | Combined species-level binary data, with columns `Species`, `Leaves`, `Geo`, `Fruit`, `Thorn`, `Kop` and `Life_form` |
| [regime_observed_764.csv](06_Trait-dependent_diversification/data/regime_observed_764.csv) | Geographic range-breadth data for MuHiSSE |
| [MuHiSSE_sampling_reference.csv](06_Trait-dependent_diversification/data/MuHiSSE_sampling_reference.csv) | Reference used to validate sampled species, joint states and name matching in MuHiSSE |

The six individual trait tables in `06_Trait-dependent_diversification/data/` are retained for scripts that read them separately.

### Binary state coding

| Variable | Column | State 0 | State 1 |
|---|---|---|---|
| Leaf structure | `Leaves` | Simple | Compound |
| Fruit type | `Fruit` | Dry | Fleshy |
| Armature | `Thorn` | Unarmed | Armed |
| Life form | `Life_form` | Herbaceous, including subshrubs | Woody, including shrubs and trees |
| Geography-based tropicality | `Geo` | Non-tropical | Tropical |
| Climate-based tropicality | `Kop` | Non-tropical | Tropical |

Missing observations are excluded separately for each focal variable. The retained sample sizes are 752 for leaf structure, 751 for fruit type, 758 for armature, 764 for life form, 730 for geography-based tropicality and 710 for climate-based tropicality.

## 01. Phylogenetic reconstruction

Directory: [01_Phylogenetic_reconstruction/](01_Phylogenetic_reconstruction/)

| Material | Description |
|---|---|
| [gene/](01_Phylogenetic_reconstruction/gene/) | Eleven locus alignments, the concatenated supermatrix and partition definitions |
| [Rutaceae_supermatrix.fasta](01_Phylogenetic_reconstruction/gene/Rutaceae_supermatrix.fasta) | Concatenated molecular alignment |
| [Rutaceae_partition.txt](01_Phylogenetic_reconstruction/gene/Rutaceae_partition.txt) | Locus partitions |
| [tree/](01_Phylogenetic_reconstruction/tree/) | RAxML best tree, bootstrap trees and trees with branch-support labels |

The manuscript describes locus-partitioned ML inference under GTR+GAMMA, with rapid bootstrapping and the best-tree search in the same run. This directory provides the alignment and tree materials; it does not contain a complete sequence-download-to-tree execution script.

## 02. Occurrence data and environmental extraction

Directory: [02_Environment_factors_extract/](02_Environment_factors_extract/)

| Script | Purpose |
|---|---|
| [01_distribution_assembly.R](02_Environment_factors_extract/01_distribution_assembly.R) | Retrieve and combine occurrence records, reconcile names, clean coordinates, remove duplicate species-coordinate combinations and retain records within native distributions |
| [02_extract_bio_all.R](02_Environment_factors_extract/02_extract_bio_all.R) | Extract climatic, elevation, aridity and tropicality layers; derive soil organic matter from HWSD2 data; combine environmental observations |

Prepare the species checklist, occurrence records, raster layers and soil data referenced in the scripts. GBIF downloads require the user's own account credentials. The extraction workflow reads prepared rasters; raster preparation and temporal aggregation should be established before extraction.

For missing soil organic matter values, the script uses the nearest retained HWSD2 pixel and converts organic carbon (%) to organic matter (g/kg) as `ORG_CARBON * 1.724 * 10`. Existing non-missing values are retained.

The environmental extraction script reads a broader set of variables than the downstream analyses use. The environmental PCA selects 23 variables: Bio1–Bio19, elevation, aridity index, soil organic matter and potential evapotranspiration.

## 03. Divergence-time estimation

Directory: [03_divergence_time/](03_divergence_time/)

| File | Purpose |
|---|---|
| [ML_treepl_ci.bash](03_divergence_time/ML_treepl_ci.bash) | Generate 500 bootstrap-resampled alignments, re-estimate branch lengths on a fixed ML topology, reroot the resulting trees, run treePL cross-validation and optimization, and concatenate dated trees |
| [Rutaceae_cv.config](03_divergence_time/Rutaceae_cv.config) | treePL template with six calibration constraints and numerical settings |

The action arguments are `fj`, `fe`, `reroot`, `reroot1OG`, `cv`, `prime`, `date` and `cat`. The two rerooting actions are alternative stages; inspect the downstream file names before choosing one. Run dependent stages only after the preceding jobs have completed. Several stages launch background processes.

These 500 replicates are generated specifically for dating uncertainty: their topology is fixed while branch lengths are re-estimated from resampled alignments. They are separate from the bootstrap trees generated during the initial ML tree search. Downstream analyses use the prepared 764-species chronogram or the corresponding dated-tree collection.

## 04. Diversification and environmental niche evolution

### BAMM diversification

Directory: [04_diversification/BAMM/](04_diversification/BAMM/)

| File or directory | Purpose |
|---|---|
| `BAMM1_data/`, `BAMM10_data/`, `BAMM50_data/` | Control files and genus-specific sampling files for expected shift counts of 1, 10 and 50 |
| [myPriors.txt](04_diversification/BAMM/myPriors.txt) | BAMM prior settings |
| [shifts.csv](04_diversification/BAMM/shifts.csv) | Published focal shift branches used by the supplementary assessments |
| [BAMM_plot.R](04_diversification/BAMM/BAMM_plot.R) | Process diversification output, extract tip rates and generate rate-through-time plots |
| [check_BAMM_ESS.R](04_diversification/BAMM/check_BAMM_ESS.R) | Assess MCMC effective sample sizes separately for each prior setting |
| [BAMM_diagnostics_and_prior_sensitivity.R](04_diversification/BAMM/BAMM_diagnostics_and_prior_sensitivity.R) | Check MCMC diagnostics and compare support for focal shifts across priors |
| [BAMM_existing_phytools_coincidence.R](04_diversification/BAMM/BAMM_existing_phytools_coincidence.R) | Compare posterior shifts with transitions in saved stochastic character maps |
| [BAMM_PPC.R](04_diversification/BAMM/BAMM_PPC.R) | Assess global rate trajectories using a time-dependent birth–death approximation |

Diversification runs use 30 million generations with sampling every 2,000 generations. Post-processing discards 25% burn-in. Rate-through-time plots show posterior medians.

**Prior sensitivity.** Set `root` in the diagnostics script to the BAMM directory containing `modified_tree_with_map.tre`, `shifts.csv` and the three prior-specific folders. Place the corresponding MCMC and event files in each folder. Results are written to `results_prior_sensitivity/`.

**Shift–trait coincidence.** First generate the maps in section 05. From `04_diversification/BAMM/`, point `--maps-dir` to the folder containing the saved RDS files. Specify both tropicality models explicitly. The following command checks the inputs. Remove `--check-only=true` to run the analysis.

```bash
Rscript BAMM_existing_phytools_coincidence.R . --tree=modified_tree_with_map.tre --shifts=shifts.csv --maps-dir=../../05_Trait_evolution --fruit-model=ER --geo-model=ER --kop-model=ARD --check-only=true
```

The default analysis pairs 500 draws with 1,000 age-conditioned randomizations per draw and uses a ±2 Myr window. It counts a shift once if any included trait coincides. Comparisons use branches and ages observable across the included maps. Review `reference_shift_coverage.csv` and `event_coverage_by_draw.csv` when interpreting the conditional tail probabilities. Use `--cores=1` on Windows.

**Predictive assessment.** The separate PPC script defaults to 100 posterior trajectories and 400 time intervals. It assesses global trajectories only. The simulation does not reproduce lineage-specific BAMM shifts.

### Environmental niche evolutionary rates

Directory: [04_diversification/BAMM_nich/](04_diversification/BAMM_nich/)

| File | Purpose |
|---|---|
| [bamm_nich_run_pca.R](04_diversification/BAMM_nich/bamm_nich_run_pca.R) | Calculate species means, retain complete environmental observations, perform correlation-based phylogenetic PCA and export PC1, its matching tree and BAMM priors |
| [bamm_niche_control.txt](04_diversification/BAMM_nich/bamm_niche_control.txt) | BAMM trait-model settings |
| [myPriors.txt](04_diversification/BAMM_nich/myPriors.txt) | Trait-model prior settings |

The PCA uses all 23 selected environmental variables. Its paired outputs are `niche_pc1.txt` and `niche_tree.tre`. The control file reads `../niche_tree.tre` and `./niche_pc1.txt` relative to the BAMM working directory. If both files are together, adjust `treefile` accordingly. The trait-model control file specifies 50 million generations with MCMC and event recording every 2,000 generations.

### ClaDS

[ClaDS_run.jl](04_diversification/ClaDS/ClaDS_run.jl) runs ClaDS using Julia and PANDA, saves serialized and R-compatible results, and produces tree, diversity-through-time and rate-through-time plots. The implemented sampling fraction is `0.346`.

### Pybus–Harvey gamma

Directory: [04_diversification/Pybus_gamma/](04_diversification/Pybus_gamma/)

[gamma_all_500.R](04_diversification/Pybus_gamma/gamma_all_500.R) calculates gamma for the 500 trees in [dated_500.tre](04_diversification/Pybus_gamma/dated_500.tre). It checks tree properties and summarizes variation among dated replicates, without a correction for incomplete sampling or a null-model significance test. This corresponds to Supplementary Methods S5.

From the repository root:

```bash
Rscript 04_diversification/Pybus_gamma/gamma_all_500.R 04_diversification/Pybus_gamma/dated_500.tre results/gamma_all_500
```

### Fixed-K diversity dependence

Directory: [04_diversification/DDD/](04_diversification/DDD/)

| File | Purpose |
|---|---|
| [DD_vs_CR_profile.R](04_diversification/DDD/DD_vs_CR_profile.R) | Fit the constant-rate reference, evaluate fixed-K diversity dependence, check numerical consistency and summarize conditional AIC |
| [repair_CR.R](04_diversification/DDD/repair_CR.R) | Supply the stabilized constant-rate likelihood used by the main workflow |
| [config.R](04_diversification/DDD/config.R) | Settings referenced by the standalone entry point in `repair_CR.R` |

The main workflow defines reference richness as 2,207 species, with 764 sampled and 1,443 missing species. It fits CR from five starts and an extinction-zero boundary, then evaluates K at 1.2, 1.5, 2, 3, 5 and 10 times reference richness. Each fixed-K comparison uses two estimated parameters. This corresponds to Supplementary Methods S6.

After replacing the tree path, run from the DDD directory:

```bash
Rscript DD_vs_CR_profile.R cr
Rscript DD_vs_CR_profile.R consistency
Rscript DD_vs_CR_profile.R profile
Rscript DD_vs_CR_profile.R recheck
Rscript DD_vs_CR_profile.R summary
```

`profile` appends to `results/DD_profile/DD_profile.csv`; use a fresh output file for a new full profile. The standalone `repair_CR.R` entry point is separate from sourcing its likelihood function in the main workflow.

## 05. Trait evolution

Directory: [05_Trait_evolution/](05_Trait_evolution/)

| Script | Purpose |
|---|---|
| [traits_run_code.R](05_Trait_evolution/traits_run_code.R) | Compare ER and ARD models and reconstruct armature, life form, fruit type and leaf structure |
| [tropical_run_code.R](05_Trait_evolution/tropical_run_code.R) | Compare ER and ARD models and reconstruct both tropicality variables |

These scripts use `rutaceae_time.tre` and `species_traits.csv`, with missing observations removed separately for each variable. SYM is not fitted separately because it is equivalent to ER for a binary character.

The primary reconstruction models are ARD for armature, life form, leaf structure and climate-based tropicality, and ER for fruit type and geography-based tropicality. Fruit type and both tropicality variables also have reconstructions under the alternative model because their ER–ARD AIC differences are below two. The reconstruction calls are specified explicitly rather than chosen automatically by an AIC threshold. Each reconstruction uses 1,000 stochastic maps.

For both tropicality variables, `pi = c(0, 1)` fixes the root as tropical under ER and ARD. Their reconstructions and transition counts are conditional on that root-state assumption. These analyses correspond to Supplementary Methods S7.

## 06. Trait-dependent diversification

### HiSSE model comparisons and marginal reconstruction

Directory: [06_Trait-dependent_diversification/HiSSE/](06_Trait-dependent_diversification/HiSSE/)

| Script | Purpose |
|---|---|
| [hisse_traits_modelARD.R](06_Trait-dependent_diversification/HiSSE/hisse_traits_modelARD.R) | Fit BiSSE full, BiSSE null, HiSSE full and CID2 under ARD-like transition constraints |
| [hisse_trait_modelER.R](06_Trait-dependent_diversification/HiSSE/hisse_trait_modelER.R) | Fit the corresponding ER-like models, read ARD fits and compare eight candidates per variable |
| [refit_Life_form_CID2_ARD.R](06_Trait-dependent_diversification/HiSSE/refit_Life_form_CID2_ARD.R) | Re-optimize life-form ARD-like CID2 from four starting configurations and retain the highest-likelihood result |
| [MarginRecon_best_models.R](06_Trait-dependent_diversification/HiSSE/MarginRecon_best_models.R) | Reconstruct rates under the selected models, export tip-level estimates and summarize distributions by observed state |

The fitting scripts read the six individual trait CSV files in `../data/` and use trait-specific sampling fractions. All four model classes share an extinction fraction; their character-transition constraints differ as described in Supplementary Methods S8.

The workflow dependencies are: generate the original ARD and ER fits; perform the life-form CID2 refit; update the eight-model comparison with the retained refit; then run marginal reconstruction. The ER script combines fitting and comparison, and its comparison stage expects `results_ER_ARD_comparison/Life_form_CID2_refit/Life_form.4.ARD.best.Rsave` to exist.

The selected reconstructions are leaf structure under HiSSE ARD-like, geography-based tropicality under HiSSE ER-like, climate-based tropicality under HiSSE ARD-like, fruit type under CID2 ER-like, and armature and life form under CID2 ARD-like. Rate summaries account for hidden-category assignments within each selected model; they do not average across the eight candidate models.

For Fig. 3c, `MarginRecon_best_models.R` calculates notched boxplot statistics after applying `log10` to positive net diversification rates. Axis labels show the original units. The exported rate summaries for Table S12 remain on the original scale. The plot is saved as `Fig3_net_diversification.pdf`.

### MuHiSSE: traits and geographic range breadth

Directory: [06_Trait-dependent_diversification/MuHiSSE_trait_range_breadth/](06_Trait-dependent_diversification/MuHiSSE_trait_range_breadth/)

| Script | Purpose |
|---|---|
| [MuHiSSE_parallel20_once.R](06_Trait-dependent_diversification/MuHiSSE_trait_range_breadth/MuHiSSE_parallel20_once.R) | Validate input states and sampling fractions, fit four models per variable and export model comparisons and diagnostics |
| [refit_MuHiSSE_nested_once.R](06_Trait-dependent_diversification/MuHiSSE_trait_range_breadth/refit_MuHiSSE_nested_once.R) | Perform targeted re-optimization from nested-model solutions and summarize updated fits and descriptive contrasts |

The five focal variables are `Leaves`, `Geo`, `Fruit`, `Thorn` and `Kop`. Life form is not included. Geographic range breadth distinguishes one region from two or more regions. Joint states are ordered `00`, `01`, `10`, `11`, with range breadth first and the focal variable second.

The four models are `trait_only`, `regime_only`, `additive_H2` and `joint_full_H2`, with 14, 14, 16 and 18 free parameters, respectively. They include two hidden classes and a shared extinction fraction. Sampling fractions use the joint-state counts specified in the scripts. Comparisons use AICc and Akaike weights within each four-model set.

Both scripts support `check`, `run` and `summarize` modes. Set the input paths and relevant environment variables before execution. The main script defaults to 20 workers and 100,000 evaluations; the targeted refit defaults to five workers. Set the refit source directory to the completed initial fits.

Descriptive interaction contrasts use `D = (r11 - r10) - (r01 - r00)` within each hidden class, where `r` is net diversification. They are conditional point estimates, not significance tests. These analyses correspond to Supplementary Methods S9.

## 07. Time- and environment-dependent diversification

Directory: [07_Environment-dependent_diversification/](07_Environment-dependent_diversification/)

| Script or material | Purpose |
|---|---|
| [RpandaTime.R](07_Environment-dependent_diversification/RpandaTime.R) | Fit constant-rate and time-dependent models |
| [RpandaTemp.R](07_Environment-dependent_diversification/RpandaTemp.R) | Fit constant-rate and palaeotemperature-dependent models |
| [RpandaArid.R](07_Environment-dependent_diversification/RpandaArid.R) | Fit constant-rate and arid-area-dependent models |
| [plot_net_time_temp_arid.R](07_Environment-dependent_diversification/plot_net_time_temp_arid.R) | Plot selected fitted rate curves using the parameters specified in the script |
| `fit_bd.R`, `fit_env_bd.R`, `likelihood_bd.R`, `Phi.R`, `Psi.R`, `integrate.R` | Local fitting and numerical functions sourced by the main scripts |
| [tables.summary.R](07_Environment-dependent_diversification/tables.summary.R) | Helper for summarizing replicate result tables |
| [data/temperature_px](07_Environment-dependent_diversification/data/temperature_px) | Prepared palaeotemperature series |
| [data/arid_px](07_Environment-dependent_diversification/data/arid_px) | Prepared arid-area series |

Keep the helper functions available to the `source()` calls. Each main script fits ten models, including two shared constant-rate models. The manuscript's complete candidate set therefore contains 26 distinct models: two constant-rate models and eight models for each of time, temperature and arid area. These analyses correspond to Supplementary Methods S10.

## 08. Ancestral climatic niche reconstruction

Directory: [08_Ancestral_climatic_niche_reconstruction/](08_Ancestral_climatic_niche_reconstruction/)

[Ancestral_climatic_niche_reconstruction_code.R](08_Ancestral_climatic_niche_reconstruction/Ancestral_climatic_niche_reconstruction_code.R) summarizes species-level environmental observations, calculates phylogenetic signal for the eight continuous climatic variables and reconstructs their ancestral values using Brownian-motion REML estimates from `ace`, with additional estimates from `fastAnc`.

Inputs are `rutaceae_time.tre` and the environmental observation table referenced in the script. Species are matched to the tree and missing observations are handled separately for each variable. The eight variables are Bio1, Bio11, PET, Bio12, AI, Bio2, Bio4 and Bio15. They represent thermal conditions and evaporative demand, water availability and climatic variability. Selection was based on ecological coverage and interpretability, rather than a correlation or significance threshold. This corresponds to Supplementary Methods S2.

## 09. Historical biogeography

Directory: [09_Biogeobears/](09_Biogeobears/)

| File | Purpose |
|---|---|
| [00_biogeographic_region_delineation.R](09_Biogeobears/00_biogeographic_region_delineation.R) | Evaluate 8–15 clusters and map the 14-cluster solution using the Simpson index |
| [01_Bioogeobears_run_code.R](09_Biogeobears/01_Bioogeobears_run_code.R) | Fit DEC, DIVALIKE and BAYAREALIKE, each with and without founder-event speciation |
| [TDWG_species_molecular_matchtree.txt](09_Biogeobears/TDWG_species_molecular_matchtree.txt) | Tip-range input table |
| [timeperiods.txt](09_Biogeobears/timeperiods.txt) | Time-stratum boundaries |
| [manual_dispersal_multipliers.txt](09_Biogeobears/manual_dispersal_multipliers.txt) | Time-stratified dispersal multipliers |
| [02_BSM_&_plot.R](09_Biogeobears/02_BSM_%26_plot.R) | Generate stochastic maps, summarize dispersal routes and plot temporal event counts |
| [biogeobears_DEC_vs_DECpJ.R](09_Biogeobears/biogeobears_DEC_vs_DECpJ.R) | Compare ancestral-range probabilities from saved DEC and DEC+J fits |
| [refit_DEC_DECplusJ.R](09_Biogeobears/refit_DEC_DECplusJ.R) | Helper for the optional model-refitting mode of the sensitivity script |

### Regionalization and range models

The regionalization script reads `joint_output.csv` and `2.shp`, links records by `TARGET_FID` and exports `Rutaceae_Abundance.csv` and `bioregion_k14.pdf`. The 14 clusters are an intermediate regionalization. BioGeoBEARS uses the supplied nine-area tip-range table. Areas A–I correspond to Palearctic, Central–South China, Indomalaya, Australasia, Afrotropics, Saharo–Arabian, Nearctic, Neotropics and Pacific islands, respectively.

### Stochastic mapping and figure production

Use the same set of 1,000 DEC+J maps for Fig. 5, Fig. 6 and Table S18. Run the following examples from `09_Biogeobears/`. Quote the script name because it contains an ampersand.

| Environment variable | Default or purpose |
|---|---|
| `BSM_DIR` | `BSM_1000`, containing the saved maps |
| `BSM_OUT` | `figures_02` inside the map directory |
| `BSM_MODEL` | `Citrus_DEC+J_M0_unconstrained_v1.Rdata`, containing the fitted object `res` |
| `BSM_MAP` | `tdwg_POWO_phylorealm_sf_new.rds`, the regional polygons for Fig. 5 |
| `BSM_ROUTES` | Optional archived route table for comparison |

```bash
# Reuse saved maps for both figures and Table S18
Rscript "02_BSM_&_plot.R"

# Produce Fig. 6 and its count table only
Rscript "02_BSM_&_plot.R" --counts-only
```

By default the script reads `RES_ana_events_tables.Rdata` and `RES_clado_events_tables.Rdata` when both are present. Otherwise it reads `DEC_J_BSM_output.rds`. Use `--rds` to select this combined file explicitly. For a new simulation, set `BSM_DIR` to an empty directory and use `--simulate` with the fitted model. The target is 1,000 successful maps, with up to 2,000 map attempts and 40,000 attempts per branch (seed 12345).

- **Fig. 5 and Table S18.** The script uses the fitted DEC+J model to assign ambiguous sources, then pools range expansions and founder events by directed route. `Table_S18_dispersal_routes.csv` includes all routes. The map displays routes with weights strictly above the 70th percentile.
- **Fig. 6.** The script counts events in non-overlapping 1-Myr bins for each map, including zero counts. `Fig6_event_bin_counts.csv` reports mean counts and the 2.5th and 97.5th percentiles across maps. Counts are unnormalized.

### Sensitivity to founder-event speciation

The DEC–DEC+J sensitivity analysis compares internal-node range probabilities and focal shift-bearing clades using saved fits. Its default `run` mode does not refit models or perform BSM. The optional `refit` mode is separate from the saved-fit comparison described in Supplementary Methods S11.

## Relationship to supplementary methods

| Supplementary section | Relevant code |
|---|---|
| Methods S1: occurrence quality control | `02_Environment_factors_extract/01_distribution_assembly.R` |
| Methods S2: ancestral climatic reconstruction | `08_Ancestral_climatic_niche_reconstruction/` |
| Methods S3: BAMM | `04_diversification/BAMM/` and `BAMM_nich/` |
| Methods S4: additional BAMM assessments | `BAMM_diagnostics_and_prior_sensitivity.R`, `BAMM_existing_phytools_coincidence.R`, `BAMM_PPC.R`, `check_BAMM_ESS.R` |
| Methods S5: gamma across dated trees | `04_diversification/Pybus_gamma/` |
| Methods S6: fixed-K diversity dependence | `04_diversification/DDD/` |
| Methods S7: transition models and reconstruction sensitivity | `05_Trait_evolution/traits_run_code.R` and `tropical_run_code.R` |
| Methods S8: HiSSE comparisons | `06_Trait-dependent_diversification/HiSSE/` |
| Methods S9: MuHiSSE | `06_Trait-dependent_diversification/MuHiSSE_trait_range_breadth/` |
| Methods S10: RPANDA models | `07_Environment-dependent_diversification/` |
| Methods S11: DEC–DEC+J sensitivity | `09_Biogeobears/biogeobears_DEC_vs_DECpJ.R` |
