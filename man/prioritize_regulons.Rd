\name{prioritize_regulons}
\alias{prioritize_regulons}
\title{Prioritize signed regulons and their target genes}
\usage{
prioritize_regulons(
  network,
  weight_column = "weight",
  min_targets = 10L,
  scores = NULL,
  top_tfs = NULL,
  top_targets = NULL
)
}
\arguments{
  \item{network}{A data frame, such as the \code{tf_gene} or \code{triplets}
    table returned by \code{\link{fit_layered_network}}. It must contain
    non-empty \code{regulator} and \code{target} identifiers and a signed
    weight column. Optional \code{region} and \code{context} columns record
    supporting regions and contexts. Identifiers can be character or factor;
    \code{context} also accepts finite numeric identifiers. Empty strings
    and missing identifiers in optional columns are excluded from counts.}
  \item{weight_column}{Name of the column containing finite, nonzero signed
    weights. Their magnitudes should be comparable across the rows supplied.}
  \item{min_targets}{Minimum number of distinct targets in a signed regulon.}
  \item{scores}{Optional data frame containing one finite numeric \code{score}
    per \code{regulator} and numeric \code{direction} (\code{1} or
    \code{-1}). Use a score computed for the intended biological context, such
    as stage partial R-squared or cell-type activity specificity, where larger
    values indicate higher priority. Scores for regulons outside the eligible
    set are ignored.}
  \item{top_tfs}{Maximum number of ranked signed regulons to return across the
    whole table, or \code{NULL} to return all eligible regulons. A regulator
    can occupy two positions, one for each direction.}
  \item{top_targets}{Maximum number of targets to return per signed regulon,
    or \code{NULL} to return all targets.}
}
\value{
A named list with two data frames:
\describe{
  \item{\code{regulons}}{One row per retained \code{regulator} and
    \code{direction}. \code{rank} gives its overall priority,
    \code{n_targets} is the number of distinct targets before truncation,
    \code{median_abs_weight} is the median strongest absolute weight
    across those targets, and \code{score} is the supplied context score
    (\code{NA} if unavailable).}
  \item{\code{targets}}{One row per retained \code{regulator},
    \code{direction}, and \code{target}. \code{rank} is the target's
    rank within that regulon; \code{weight} and \code{abs_weight} are
    the strongest signed and absolute weights, respectively.
    \code{n_regions} and \code{n_contexts} count distinct identifiers across
    all rows for that signed target (\code{NA} when the corresponding input
    column is absent). \code{best_regions} is a list column containing every
    distinct region tied at the strongest absolute weight, in identifier
    order, or an empty character vector when no such region is recorded.}
}
}
\description{
Shortlists regulators and individual targets from an existing network.
Each regulator is split into positive and negative regulons according to the
sign of its fitted weights.
}
\details{
For each signed regulon and target, only the row with the largest absolute
weight contributes to the ranking. Extra paths, contexts, or repeated rows do
not increase that target's weight or the regulon's target count. An edge
observed with both signs appears separately in each signed regulon. Target
ranks descend by strongest absolute weight; ties follow target identifier
order.

With no \code{scores}, regulons rank by decreasing target count, then by
decreasing median absolute weight, followed by regulator identifier and
positive direction first. This is a hub shortlist of the supplied network.
With \code{scores}, the score is the first ranking criterion; the network
criteria break ties. Eligible regulons without a score appear at the end
with \code{NA} ranks when \code{top_tfs} is \code{NULL}; a numeric limit
returns only ranked regulons. Both limits are applied after ranks have been
computed.

For \code{weight} from \code{fit_layered_network}, the magnitude is ordinal
deletion evidence within the supplied endpoint table. Ranking summarizes the
edges retained by the fitting and screening steps. Compare contexts only
when the inputs share a comparable candidate set and weight scale, or rank
their independently fitted networks separately. Any biological interpretation
of a context score follows the analysis that produced it.
}
\examples{
network <- data.frame(
  regulator = c("TF1", "TF1", "TF1", "TF1", "TF2"),
  target = c("G1", "G1", "G2", "G2", "G2"),
  weight = c(0.8, 0.6, 0.7, -0.5, 0.9),
  region = c("r1", "r2", "r3", "r4", "r3")
)
hub <- prioritize_regulons(network, min_targets = 1L, top_tfs = 2L)
hub$regulons
hub$targets

stage_scores <- data.frame(
  regulator = c("TF1", "TF2"),
  direction = c(1L, 1L),
  score = c(0.12, 0.28)
)
prioritize_regulons(network, min_targets = 1L, scores = stage_scores,
                    top_tfs = 1L, top_targets = 1L)
}
\seealso{\code{\link{fit_layered_network}}, \code{\link{prioritize_features}}}
