# Changelog

## multiCSN (development version)

- **compatibility**: Use `cores` for motif scanning in
  [`find_motifs()`](https://mengxu98.github.io/multiCSN/reference/find_motifs.md)
  and
  [`prepare_candidates()`](https://mengxu98.github.io/multiCSN/reference/prepare_candidates.md).
  The `motif_cores` argument is deprecated.
- **fix**: Use gene identifiers in PageRank plots and preserve state
  labels in transition networks.

## multiCSN 0.1.0

- **feat**: Model within-state dynamics with natural cubic splines using
  [`build_spline_design()`](https://mengxu98.github.io/multiCSN/reference/build_spline_design.md)
  and
  [`fit_within_state_dynamics()`](https://mengxu98.github.io/multiCSN/reference/fit_within_state_dynamics.md).
  Bootstrap rows with
  [`stratified_bootstrap_rows()`](https://mengxu98.github.io/multiCSN/reference/stratified_bootstrap_rows.md)
  and visualize fitted curves with
  [`plot_within_state_curves()`](https://mengxu98.github.io/multiCSN/reference/plot_within_state_curves.md).
- **perf**: Scan motifs in parallel batches with
  [`find_motifs()`](https://mengxu98.github.io/multiCSN/reference/find_motifs.md)
  and
  [`prepare_candidates()`](https://mengxu98.github.io/multiCSN/reference/prepare_candidates.md).
- **feat**: Add
  [`plot_circular_network()`](https://mengxu98.github.io/multiCSN/reference/plot_circular_network.md),
  [`plot_regulatory_locus()`](https://mengxu98.github.io/multiCSN/reference/plot_regulatory_locus.md)
  and
  [`plot_peak_metaprofile()`](https://mengxu98.github.io/multiCSN/reference/plot_peak_metaprofile.md).
- **compatibility**: Use consistent state labels such as `state_1`
  across trajectory partitions, gene assignments, subnetworks and
  heatmaps. Normalize saved assignments when reading them.
