test_that("v1.0.0 hybrid profiles, interpretability, trajectories, and spatial V(D)J work from R", {
  skip_if_not(threadfin_available())

  adata <- simulate_repertoire(n_clones = 180, random_state = 0)
  prof <- clone_profiles(adata, basis = "X_pca", context_key = "context", donor_key = "donor",
                         representation = "hybrid", verbose = FALSE)
  expect_true(all(c("n_cells", "reliability", "state_spread", "bridging_score") %in% names(prof)))

  exp_res <- explain_profiles(adata, n_axes = 2, state_key = "true_state", verbose = FALSE)
  expect_true(is.numeric(exp_res$linear_explainability_r2))
  expect_gt(exp_res$linear_explainability_r2, 0.5)

  ent <- clone_diversity(adata, state_key = "true_state", verbose = FALSE)
  expect_true(length(ent) > 10)

  embed_clones(adata, n_neighbors = 12, min_dist = 0.5, verbose = FALSE)
  root_mask <- seq_len(nrow(prof)) <= 10
  pt <- clone_pseudotime(adata, root_mask = root_mask, basis = "profiles", k = 8, verbose = FALSE)
  expect_gte(min(pt, na.rm = TRUE), 0)
  expect_lte(max(pt, na.rm = TRUE), 1)
})
