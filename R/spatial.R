# Spatial V(D)J biology wrappers mirroring threadfin.sp in Python (v1.0.0).

#' One-call spatial V(D)J clone analysis
#'
#' Runs `threadfin.sp.run_spatial()`: dominant-clone assignment per spot (when `receptor_df` is provided),
#' receptor-blind lineage-intrinsic renormalization and PCA, empirical-Bayes hybrid clone profiling,
#' section-stratified clonal coherence QC, clone embedding, zero-shared-spot physical spatial co-localization
#' testing, and optional bridging-clone and 3-D serial-section persistence analysis.
#'
#' @param x A Python AnnData ([as_anndata()]), Seurat object, SingleCellExperiment, `.h5ad` file path,
#'   or a [run_threadfin()] result.
#' @param ... Arguments of `threadfin.sp.run_spatial()`, by name: `receptor_df`, `spot_key`, `clone_key`,
#'   `count_key`, `section_key`, `coord_keys`, `obsm_spatial_key`, `gene_panel`, `min_panel_umi`,
#'   `compartment_key`, `basis`, `representation` (`"hybrid"` default), `embed_method`,
#'   `n_perm_coherence`, `n_perm_spatial`, `n_jobs`, `random_state`, `verbose`.
#' @inheritParams as_anndata
#' @return A list containing `clones`, `coherence`, `embedding`, `colocalization`, and optionally
#'   `dominant_clones`, `bridges`, and `cross_section`, with the underlying AnnData attached as attribute `"adata"`.
#' @family spatial analysis
#' @export
run_spatial <- function(x, ..., assay = NULL, layer = "counts", reductions = TRUE) {
  .require_threadfin()
  adata <- if (inherits(x, "threadfin_result") || .is_py(x)) .adata_of(x) else .adata_arg(x, assay = assay, layer = layer, reductions = reductions)
  dots <- list(...)
  if (!is.null(dots[["receptor_df"]]) && is.data.frame(dots[["receptor_df"]])) {
    dots[["receptor_df"]] <- .contigs_to_py(dots[["receptor_df"]])
  }
  if (!is.null(dots[["gene_panel"]])) {
    dots[["gene_panel"]] <- .names_arg(dots[["gene_panel"]])
  }
  py <- .call_py(c("sp", "run_spatial"), list(adata), .kwargs(dots))
  res <- .result_value(py)
  attr(res, "adata") <- adata
  res
}

#' Assign one dominant clone per spatial spot or bead
#'
#' Runs `threadfin.sp.assign_dominant_clones()`: resolves multi-clone capture within spots by selecting the
#' clone with highest UMI/read count per spot and recording spot dominance fraction and clone count.
#'
#' @inheritParams clone_profiles
#' @param receptor_df Data frame (or pandas DataFrame) mapping spots to clone IDs and optional UMI/read counts.
#' @param ... Further arguments of `assign_dominant_clones()`: `spot_key`, `clone_key`, `count_key`,
#'   `min_purity`, `out_clone_key`, `verbose`.
#' @return A data frame of per-spot dominant clone assignments.
#' @family spatial analysis
#' @export
assign_dominant_clones <- function(x, receptor_df, ...) {
  rdf <- if (is.data.frame(receptor_df)) .contigs_to_py(receptor_df) else receptor_df
  .frame(.call_py(c("sp", "assign_dominant_clones"), list(.adata_of(x), rdf), .kwargs(list(...))))
}

#' Build a receptor-blind lineage-intrinsic spatial embedding
#'
#' Runs `threadfin.sp.prepare_spatial_embedding()`: excludes immunoglobulin and TCR genes, optionally
#' restricts to a curated lineage-intrinsic gene panel with spot-wise renormalization to remove non-B/T
#' stromal dilution, and stores the PCA in `adata.obsm["X_threadfin"]`.
#'
#' @inheritParams clone_profiles
#' @param gene_panel Optional character vector of lineage-intrinsic non-receptor genes.
#' @param ... Further arguments of `prepare_spatial_embedding()`: `counts_layer`, `min_panel_umi`,
#'   `n_top_genes`, `n_comps`, `key_added`, `random_state`, `verbose`.
#' @return The AnnData, invisibly (changed in place).
#' @family spatial analysis
#' @export
prepare_spatial_embedding <- function(x, gene_panel = NULL, ...) {
  adata <- .adata_of(x)
  kw <- c(list(...), if (!is.null(gene_panel)) list(gene_panel = .names_arg(gene_panel)))
  .call_py(c("sp", "prepare_spatial_embedding"), list(adata), .kwargs(kw))
  invisible(if (inherits(x, "threadfin_result")) adata else x)
}

#' Zero-shared-spot physical spatial co-localization test
#'
#' Runs `threadfin.sp.spatial_colocalization()`: tests whether transcriptionally similar clones occupy
#' nearby physical tissue neighbourhoods using only physically nearest distinct clones sharing zero spots.
#'
#' @inheritParams clone_profiles
#' @param ... Arguments of `spatial_colocalization()`: `coord_keys`, `obsm_spatial_key`, `section_key`,
#'   `axis`, `k` (10), `n_perm` (1000), `random_state`, `verbose`.
#' @return A `threadfin_dict` list with `spearman_rho`, `null_mean`, `p_value`, `n_clones`, `k`, and `n_perm`.
#' @family spatial analysis
#' @export
spatial_colocalization <- function(x, ...) {
  .dict_result(
    .call_py(c("sp", "spatial_colocalization"), list(.adata_of(x)), .kwargs(list(...))),
    "threadfin_spatial_colocalization"
  )
}

#' 3-D serial-section clonal persistence test
#'
#' Runs `threadfin.sp.cross_section_persistence()`: fits Threadfin independently on two serial tissue
#' sections and tests whether shared clones preserve their transcriptional axis positions across sections.
#'
#' @inheritParams clone_profiles
#' @param section_key Metadata column naming the serial tissue section of each spot.
#' @param ... Further arguments of `cross_section_persistence()`: `sections`, `clone_key`, `basis`,
#'   `representation`, `min_cells`, `random_state`, `verbose`.
#' @return A `threadfin_dict` list with `spearman_rho`, `p_value`, `n_shared_clones`, and per-clone `table`.
#' @family spatial analysis
#' @export
cross_section_persistence <- function(x, section_key, ...) {
  .dict_result(
    .call_py(c("sp", "cross_section_persistence"), list(.adata_of(x), section_key), .kwargs(list(...))),
    "threadfin_cross_section"
  )
}

#' Identify multi-compartment spatial bridging clones
#'
#' Runs `threadfin.sp.spatial_bridges()`: classifies clones spanning >= 2 distinct anatomical compartments
#' versus pure single-compartment clones and attaches compartment classes to the clone table.
#'
#' @inheritParams clone_profiles
#' @param compartment_key Metadata column naming each spot's anatomical compartment (e.g. H&E annotation).
#' @param ... Further arguments of `spatial_bridges()`: `clone_key`, `min_per_compartment`, `trajectory_key`,
#'   `verbose`.
#' @return A data frame of per-clone compartment counts, `is_bridging`, `compartment_class`, and `profile_pc1`.
#' @family spatial analysis
#' @export
spatial_bridges <- function(x, compartment_key, ...) {
  .frame(.call_py(c("sp", "spatial_bridges"), list(.adata_of(x), compartment_key), .kwargs(list(...))))
}
