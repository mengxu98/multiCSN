# multiCSN (development version)

* **compatibility**: Use `cores` for motif scanning in `find_motifs()` and
  `prepare_candidates()`. The `motif_cores` argument is deprecated.
* **fix**: Use gene identifiers in PageRank plots and preserve state labels in
  transition networks.

# multiCSN 0.1.0

* **feat**: Model within-state dynamics with natural cubic splines using
  `build_spline_design()` and `fit_within_state_dynamics()`. Bootstrap rows with
  `stratified_bootstrap_rows()` and visualize fitted curves with
  `plot_within_state_curves()`.
* **perf**: Scan motifs in parallel batches with `find_motifs()` and
  `prepare_candidates()`.
* **feat**: Add `plot_circular_network()`, `plot_regulatory_locus()` and
  `plot_peak_metaprofile()`.
* **compatibility**: Use consistent state labels such as `state_1` across trajectory
  partitions, gene assignments, subnetworks and heatmaps. Normalize saved assignments
  when reading them.
