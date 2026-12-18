# Threadfin for R (`threadfinR`, `v1.0.0`)

**Compare immune clones—not just single cells or mixed tissue spots—from paired single-cell and spatial V(D)J (BCR, TCR, or lineage-barcoded) data directly in R (`Seurat`, `SingleCellExperiment`, or `.h5ad`).**

[![R-CMD-check](https://github.com/Reynold4k/threadfinR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Reynold4k/threadfinR/actions/workflows/R-CMD-check.yaml)
[![PyPI version](https://img.shields.io/pypi/v/threadfin?style=flat-square&color=2a78d6&label=threadfin%20Python)](https://pypi.org/project/threadfin/)
[![MIT licence](https://img.shields.io/badge/licence-MIT-2a78d6?style=flat-square)](LICENSE.md)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.23824521-2a78d6?style=flat-square)](https://doi.org/10.5281/zenodo.23824521)

> **Note on package name:** The GitHub repository is **`Reynold4k/threadfinR`**, and once installed you load it in R with **`library(threadfin)`**. Every analysis runs inside the synchronized Python [`Threadfin`](https://github.com/Reynold4k/Threadfin) (`v1.0.0`) engine via `reticulate`, so every single number matches Python identically.

<p align="center">
  <img src="https://raw.githubusercontent.com/Reynold4k/Threadfin/main/docs/_static/threadfin_workflow.png" width="100%" alt="Threadfin v1.0.0 workflow: receptor-masked single-cell and spatial V(D)J embedding, hybrid multi-scale ORF + exact mean BLUP clone profiles, clonal coherence test, clone map, feature interpretability, programmes, and spatial tissue reconstruction.">
</p>

## Why use `threadfin` in R? (Plain-English beginner guide)

Standard single-cell workflows in `Seurat` or `SingleCellExperiment` treat every cell as an independent observation. For clonal biology, that causes four problems:
1. **Giant clones hijack cell-level tests** (pseudoreplication—a 200-cell clone gets 200 votes while a 2-cell clone gets 2).
2. **Simple clone averages erase mixed ("bridging") clones** spanning germinal-centre + plasma-cell or follicular + extrafollicular niches.
3. **Most *in vivo* clones have only 2–5 cells**—methods with a `≥ 10`-cell floor throw away 70–98% of your repertoire.
4. **Spatial V(D)J spots mix B/T cells with surrounding stroma** ("fruit smoothie" bystander dilution).

`threadfin` (`v1.0.0`) solves all four in seconds on standard CPUs:
- **Hybrid multi-scale ORF + exact mean BLUP clone profiles (`representation = "hybrid"` default)**: retains **100% of clones with ≥ 2 cells**, delivers **> 92% direct linear explainability** back to non-IG genes (`explain_profiles()`), separates real multi-compartment bridging clones (`state_spread` & `bridging_score`), and runs **5–40× faster** than earlier releases (and **> 1,000× faster** than optimal-transport tools like `Clonotrace`).
- **First-class Spatial V(D)J biology (`run_spatial()`, `spatial_colocalization()`, `cross_section_persistence()`, `spatial_bridges()`)**: removes stromal bystander mixing via lineage-intrinsic panel renormalization, tests physical co-localization strictly across **zero-shared-spot** neighbours, and tracks 3-D serial-section clonal persistence.
- **Branching trajectories & interpretability**: `embed_featuremap()`, `clone_pseudotime()`, `branch_dynamics()`, `explain_profiles()`, `clone_diversity()`, `compare_representations()`.

## Vignette roadmap (pick where to start)

| Goal | Open this vignette | Data |
|---|---|---|
| **First run in ~1 minute** with known ground truth (zero downloads) | `vignette("threadfin")` ([source](vignettes/threadfin.Rmd)) | Simulated (offline) |
| **Run on your own `Seurat` or `SingleCellExperiment`** (+ `scRepertoire`, 10x/AIRR contigs, choosing keys) | `vignette("your_data_seurat_sce")` ([source](vignettes/your_data_seurat_sce.Rmd)) | Your R objects |
| **Spatial V(D)J biology, gene attribution & branching trajectories** *(new in v1.0.0)* | `vignette("spatial_vdj_and_interpretability")` ([source](vignettes/spatial_vdj_and_interpretability.Rmd)) | Visium / Slide-seq / any repertoire |
| **Time points, SHM export lag, heritability, T cells, barcodes & frozen models** | `vignette("advanced_analyses")` ([source](vignettes/advanced_analyses.Rmd)) | Longitudinal / T / trees |
| **Plain-English beginner docs & Python tutorials 01–09** | [Background](https://github.com/Reynold4k/Threadfin/blob/main/docs/background.md) · [Tutorials 01–09](https://github.com/Reynold4k/Threadfin/blob/main/docs/tutorials/index.md) · [FAQ](https://github.com/Reynold4k/Threadfin/blob/main/docs/faq.md) | Reference |

## Installation (one-time setup)

```r
install.packages("remotes")
remotes::install_github("Reynold4k/threadfinR")

# Creates a self-contained "r-threadfin" Python environment with threadfin[dandelion] (>= 1.0.0)
threadfin::install_threadfin()
```

**Restart R** after `install_threadfin()`. Check that everything loads cleanly with `threadfin::threadfin_available()`.

## Quickstart

### 1. Offline single-cell run in ~1 minute (no download needed)

```r
library(threadfin)

adata <- simulate_repertoire(n_clones = 600, random_state = 0)
res <- run_threadfin(
  adata,
  donor_key = "donor",
  sample_key = "context",
  basis = "X_pca",
  state_key = "true_state",
  test = "true_programme"
)

summary(res)                                # plain-English report of every test and warning
plot_overview(res)                          # clone map, coherence null, stability, composition
exp <- explain_profiles(res, state_key = "true_state")  # direct non-IG gene & state attribution
head(res$clones)                            # one row per clone (>= 2 cells), with state_spread & bridging_score
```

### 2. On your own `Seurat` or `SingleCellExperiment`

```r
library(threadfin)

contigs <- read.csv("filtered_contig_annotations.csv")

res <- run_threadfin(
  seurat_obj,
  bcr = contigs,                           # omit if seurat_obj$clone_id is already set (e.g. from scRepertoire)
  donor_key = "donor",                     # biological individual
  sample_key = "donor",                    # nuisance context to centre on (never a tissue/gate you test!)
  strata_key = "sample",                   # finest library/tube unit for coherence permutations
  state_key = "cell_type",                 # RNA cell types (describes programmes only)
  test = c("isotype", "antigen_binding"),  # orthogonal held-out labels to test
  n_jobs = 8
)

summary(res)
plot_overview(res, file = "threadfin_overview.pdf")

# Attach clone programmes back onto your Seurat object for DimPlot()
seurat_obj$clone_programme <- res$cells$clone_programme[match(colnames(seurat_obj), res$cells$cell)]
```

### 3. Spatial V(D)J biology in 4 lines (Visium, Slide-seq, SIRUP)

```r
library(threadfin)

sp_res <- run_spatial(
  spatial_seurat_or_h5ad,
  clone_key = "clone_id",
  section_key = "section",
  coord_keys = c("x_um", "y_um"),
  gene_panel = b_intrinsic_non_ig_genes,   # strips bystander stromal mixing + IG genes
  compartment_key = "he_zone",             # optional H&E annotation for bridging clones
  n_jobs = 8
)

sp_res$coherence          # section-stratified spatial V(D)J library QC
sp_res$colocalization     # zero-shared-spot physical spatial co-localization test
sp_res$cross_section      # 3-D serial-section clonal persistence
plot_spatial_clones(sp_res, section_key = "section", file = "spatial_clones.pdf")
plot_spatial_bridges(sp_res, section_key = "section", top_n = 5, file = "spatial_bridges.pdf")
```

### Reading the four main outputs

| Question | R object | What to check |
|---|---|---|
| **1. Do sister cells share state?** | `res$coherence` | `icc` vs `null_mean` (shuffled within `strata_key`), `excess`, and `p_value`. |
| **2. How are clones arranged & what genes drive them?** | `res$clones`, `explain_profiles(res)` | Connected Clone UMAP (`x`, `y`), `state_spread`/`bridging_score`, linear explainability `R²`, and top non-IG genes. |
| **3. Which clones behave alike?** | `res$programmes`, `res$composition` | Bootstrap Jaccard `stability`: **≥ 0.75** stable, **0.60–0.75** borderline, **< 0.60** do not interpret as discrete clusters. |
| **4. Do orthogonal labels or physical tissue niches match clones?** | `res$profile_tests`, `res$tests`, `sp_res$colocalization` | Profile-space `R²` vs donor × clone-size null; per-programme effects (FDR < 0.05); zero-shared-spot spatial co-localization `rho`. |

> **Five quick guardrails:** (1) Never filter out small clones by reliability (`min_cells = 2` shrinks small clones automatically); (2) never put a tissue, time point, or FACS gate you want to test into `sample_key` (use `sample_key = "donor", strata_key = "sample"`); (3) never pass `section_key` as `donor_key` when clones span 3-D serial tissue slices; (4) heed `sample_level = TRUE` warnings; (5) validate with non-RNA measurements (isotype, SHM, antigen binding, surface proteins, H&E microanatomy, or longitudinal follow-up).

## Full Python API access via `tf$`

`tf` exposes the complete Python `threadfin` (`v1.0.0`) package directly in R with automatic integer conversion:

```r
# Score any 2-D clone map
tf$tl$map_quality(py_object(res)$adata$uns[["threadfin"]][["profiles"]][["features"]], res$clones[, c("x", "y")])

# Frozen cross-cohort / spatial expression model
frozen <- tf$pp$FrozenExpressionModel$fit(adata_ref, n_top_genes = 2000L, n_comps = 30L)
X_query <- frozen$transform(adata_query)

# Within-clone mutation-tree heritability
tf$tl$lineage_heritability(y, forest)
```

## Troubleshooting (R & `reticulate`)

| Issue | Cause & 1-line fix |
|---|---|
| `threadfin_available()` returns `FALSE` | Run `threadfin::install_threadfin()`, then **restart R** before calling `library(threadfin)`. |
| Want to use your own conda/venv Python | Set `Sys.setenv(RETICULATE_PYTHON = "/path/to/python")` (or in `.Renviron`) **before** loading `library(threadfin)`. |
| Reproducibility across R sessions (`PYTHONHASHSEED`) | Handled automatically: clone calling runs under seed `0` in every session. |
| Seurat v5 split layers (`counts.1`, `counts.2`) | Run `SeuratObject::JoinLayers(seurat_obj)` before calling `run_threadfin()` or `run_spatial()`. |
| Using `scRepertoire` clone IDs | Prefix clone IDs with donor (`seurat_obj$clone_id <- paste0(seurat_obj$donor, "|", seurat_obj$CTstrict)`) and omit `bcr`. |

## Citation and licence

Cite `Threadfin` (`v1.0.0`) using [CITATION.cff](https://github.com/Reynold4k/Threadfin/blob/main/CITATION.cff) (Zenodo DOI [10.5281/zenodo.23824521](https://doi.org/10.5281/zenodo.23824521)); `res$methods` prints a ready-to-paste Methods paragraph with exact package versions. Released under the [MIT Licence](LICENSE.md).
