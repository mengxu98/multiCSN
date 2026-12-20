# Changelog

## multiCSN (development version)

- fix: Use gene identifiers for PageRank plots and preserve state labels
  in transition networks.
- feat: Use `cores` for motif scanning in
  [`find_motifs()`](https://mengxu98.github.io/multiCSN/reference/find_motifs.md)
  and
  [`prepare_candidates()`](https://mengxu98.github.io/multiCSN/reference/prepare_candidates.md).
  The `motif_cores` argument is deprecated.

## multiCSN 0.1.0

- Added compiled C++ (`RcppArmadillo`) within-state conditional
  natural-cubic-spline varying-coefficient dynamics engine
  ([`build_spline_design()`](https://mengxu98.github.io/multiCSN/reference/build_spline_design.md),
  [`fit_within_state_dynamics()`](https://mengxu98.github.io/multiCSN/reference/fit_within_state_dynamics.md),
  [`stratified_bootstrap_rows()`](https://mengxu98.github.io/multiCSN/reference/stratified_bootstrap_rows.md),
  and
  [`plot_within_state_curves()`](https://mengxu98.github.io/multiCSN/reference/plot_within_state_curves.md)).

- Added native parallel batched motif scanning (`motif_cores`,
  `motif_batch_size`) in
  [`find_motifs()`](https://mengxu98.github.io/multiCSN/reference/find_motifs.md)
  and
  [`prepare_candidates()`](https://mengxu98.github.io/multiCSN/reference/prepare_candidates.md).

- Added pure `ggplot2` publication plotting helpers:
  [`plot_circular_network()`](https://mengxu98.github.io/multiCSN/reference/plot_circular_network.md),
  [`plot_regulatory_locus()`](https://mengxu98.github.io/multiCSN/reference/plot_regulatory_locus.md),
  and
  [`plot_peak_metaprofile()`](https://mengxu98.github.io/multiCSN/reference/plot_peak_metaprofile.md).

- Updated package metadata and documentation consistently to multilayer
  cell-state-specific gene regulatory networks.

- Trajectory partitions, gene assignments, subnetworks, and heatmap
  annotations now use state terminology consistently, with default IDs
  such as state_1. Existing saved assignments are normalized when read
  by the new interfaces.

- Initial release.

- Removed the unused dynamic_genes and dynamic_genes_new interfaces,
  their legacy GAM implementation, and the gam dependency. State
  inference now uses
  [`inferCSN::select_trend_features()`](https://mengxu98.github.io/inferCSN/reference/select_trend_features.html).

- XGBoost fitting uses xgb.train with DMatrix input and maps nthread =
  -1 to the native all-thread setting, avoiding removed high-level API
  arguments.
