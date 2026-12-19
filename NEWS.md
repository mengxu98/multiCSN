# multiCSN (development version)

* fix: Use gene identifiers for PageRank plots and preserve state labels in transition networks.
* feat: Use `cores` for motif scanning in `find_motifs()` and `prepare_candidates()`. The `motif_cores` argument is deprecated.

# multiCSN 0.1.0

* Added compiled C++ (`RcppArmadillo`) within-state conditional natural-cubic-spline
  varying-coefficient dynamics engine (`build_spline_design()`,
  `fit_within_state_dynamics()`, `stratified_bootstrap_rows()`, and
  `plot_within_state_curves()`).
* Added native parallel batched motif scanning (`motif_cores`, `motif_batch_size`)
  in `find_motifs()` and `prepare_candidates()`.
* Added pure `ggplot2` publication plotting helpers: `plot_circular_network()`,
  `plot_regulatory_locus()`, and `plot_peak_metaprofile()`.
* Updated package metadata and documentation consistently to multilayer
  cell-state-specific gene regulatory networks.
* Trajectory partitions, gene assignments, subnetworks, and heatmap annotations
  now use state terminology consistently, with default IDs such as state_1.
  Existing saved assignments are normalized when read by the new interfaces.

* Initial release.

* Removed the unused dynamic_genes and dynamic_genes_new interfaces, their
  legacy GAM implementation, and the gam dependency. State inference now uses
  `inferCSN::select_trend_features()`.
* XGBoost fitting uses xgb.train with DMatrix input and maps nthread = -1 to
  the native all-thread setting, avoiding removed high-level API arguments.
