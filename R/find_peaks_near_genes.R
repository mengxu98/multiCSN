collapse_gene_bodies <- function(genes) {
  if (!length(genes)) {
    return(genes)
  }
  gene_names <- as.character(S4Vectors::mcols(genes)$gene_name)
  if (is.null(gene_names) || length(gene_names) != length(genes)) {
    log_message(
      "genes must carry a non-empty gene_name metadata column",
      message_type = "error"
    )
  }
  seq_chr <- as.character(GenomicRanges::seqnames(genes))
  str_chr <- as.character(GenomicRanges::strand(genes))
  starts <- as.integer(IRanges::start(genes))
  ends <- as.integer(IRanges::end(genes))
  valid <- !is.na(gene_names) &
    nzchar(gene_names) &
    !is.na(seq_chr) &
    nzchar(seq_chr)
  if (!all(valid)) {
    gene_names <- gene_names[valid]
    seq_chr <- seq_chr[valid]
    str_chr <- str_chr[valid]
    starts <- starts[valid]
    ends <- ends[valid]
  }
  if (!length(gene_names)) {
    return(genes[0])
  }
  is_dir <- str_chr %in% c("+", "-")
  pair_key <- paste(gene_names, seq_chr, sep = "\r")
  dir_pairs <- unique(pair_key[is_dir])
  keep <- is_dir | !(pair_key %in% dir_pairs)
  gene_names <- gene_names[keep]
  seq_chr <- seq_chr[keep]
  str_chr <- str_chr[keep]
  starts <- starts[keep]
  ends <- ends[keep]

  group_key <- paste(gene_names, seq_chr, str_chr, sep = "\r")
  ord <- order(group_key)
  gk <- group_key[ord]
  gn <- gene_names[ord]
  sc <- seq_chr[ord]
  st <- str_chr[ord]
  s0 <- starts[ord]
  e0 <- ends[ord]
  runs <- rle(gk)
  n_grp <- length(runs$lengths)
  idx_end <- cumsum(runs$lengths)
  idx_start <- idx_end - runs$lengths + 1L

  out_start <- integer(n_grp)
  out_end <- integer(n_grp)
  for (k in seq_len(n_grp)) {
    a <- idx_start[k]
    b <- idx_end[k]
    if (a == b) {
      out_start[k] <- s0[a]
      out_end[k] <- e0[a]
    } else {
      out_start[k] <- min(s0[a:b])
      out_end[k] <- max(e0[a:b])
    }
  }

  collapsed <- GenomicRanges::GRanges(
    seqnames = sc[idx_start],
    ranges = IRanges::IRanges(start = out_start, end = out_end),
    strand = st[idx_start],
    gene_name = gn[idx_start]
  )
  si <- GenomeInfoDb::seqinfo(genes)
  if (length(si) > 0L) {
    common_lv <- intersect(
      GenomeInfoDb::seqlevels(collapsed),
      GenomeInfoDb::seqlevels(si)
    )
    if (length(common_lv) == length(GenomeInfoDb::seqlevels(collapsed))) {
      GenomeInfoDb::seqinfo(collapsed) <- si[GenomeInfoDb::seqlevels(collapsed)]
    }
  }
  collapsed
}

#' Find peaks or regions near gene body or TSS
#'
#' @md
#' @param peaks A `GRanges` object with peak regions.
#' @param genes A `GRanges` object with gene coordinates.
#' @param method Character specifying the method to link peak overlapping motif regions to nearby genes.
#' One of 'Signac' or 'GREAT'.
#' @param upstream Integer defining the distance upstream of the gene/TSS to consider.
#' @param downstream Integer defining the distance downstream of the gene/TSS to consider.
#' @param extend Integer defining the distance from the upstream and downstream of the
#' basal regulatory region. Used only when method is 'GREAT'.
#' @param sep Vector of separators to use for genomic string.
#' @param only_tss Logical value. Measure distance from the TSS (`TRUE`)
#' or from the entire gene body (`FALSE`).
#' @param verbose Logical value. Display messages
#' @return A sparse binary Matrix with gene/peak matches.
#' @export
find_peaks_near_genes <- function(
  peaks,
  genes,
  sep = c("-", "-"),
  method = c("Signac", "GREAT"),
  upstream = 100000,
  downstream = 0,
  extend = 1000000,
  only_tss = FALSE,
  verbose = TRUE
) {
  method <- match.arg(method)

  if (method == "Signac") {
    genes <- collapse_gene_bodies(genes)
    if (only_tss) {
      genes <- IRanges::resize(x = genes, width = 1, fix = "start")
    }
    genes_extended <- suppressWarnings(
      expr = Signac::Extend(
        genes,
        upstream = upstream,
        downstream = downstream
      )
    )
    overlaps <- IRanges::findOverlaps(
      query = peaks,
      subject = genes_extended,
      type = "any",
      select = "all",
      ignore.strand = TRUE
    )
    hit_matrix <- Matrix::sparseMatrix(
      i = S4Vectors::queryHits(overlaps),
      j = S4Vectors::subjectHits(overlaps),
      x = 1,
      dims = c(
        length(peaks),
        length(genes_extended)
      )
    )
    rownames(hit_matrix) <- ranges_to_string(grange = peaks, sep = sep)
    colnames(hit_matrix) <- genes_extended$gene_name
  } else if (method == "GREAT") {
    utils::data(EnsDb.Hsapiens.v93.annot.UCSC.hg38, envir = environment())
    gene_annot_use <- EnsDb.Hsapiens.v93.annot.UCSC.hg38[
      which(EnsDb.Hsapiens.v93.annot.UCSC.hg38$gene_name %in% genes$gene_name),
    ]
    gene_annot_tss <- data.frame(
      seqnames = GenomicRanges::seqnames(gene_annot_use),
      start = gene_annot_use$tss,
      end = gene_annot_use$tss,
      strand = GenomicRanges::strand(gene_annot_use)
    )
    tss <- GenomicRanges::GRanges(gene_annot_tss)
    basal_reg <- suppressWarnings(
      expr = Signac::Extend(
        tss,
        upstream = upstream,
        downstream = downstream
      )
    )
    basal_overlaps <- suppressWarnings(
      IRanges::findOverlaps(
        query = peaks,
        subject = basal_reg,
        type = "any",
        select = "all",
        minoverlap = 2
      )
    )
    peak_all <- ranges_to_string(grange = peaks, sep = sep)
    basal_peak_mapped_idx <- S4Vectors::queryHits(basal_overlaps)
    peak_unmapped_idx <- setdiff(seq_along(peak_all), basal_peak_mapped_idx)
    peak_unmapped <- peak_all[peak_unmapped_idx]
    peak_unmapped_region <- string_to_ranges(peak_unmapped)
    gene_bound <- GenomicRanges::GRanges(gene_annot_use)
    body_overlaps <- IRanges::findOverlaps(
      query = peak_unmapped_region,
      subject = gene_bound,
      type = "any",
      select = "all",
      minoverlap = 2
    )
    body_peak_mapped_idx <- peak_unmapped_idx[S4Vectors::queryHits(
      body_overlaps
    )]
    peak_mapped_idx <- c(basal_peak_mapped_idx, body_peak_mapped_idx)
    peak_unmapped_idx <- setdiff(seq_along(peak_all), peak_mapped_idx)
    peak_unmapped <- peak_all[peak_unmapped_idx]
    peak_unmapped_region <- string_to_ranges(peak_unmapped)
    extend_reg <- suppressWarnings(
      expr = Signac::Extend(
        basal_reg,
        upstream = extend,
        downstream = extend
      )
    )
    extended_overlaps <- suppressWarnings(
      IRanges::findOverlaps(
        query = peak_unmapped_region,
        subject = extend_reg,
        type = "any",
        select = "all",
        minoverlap = 2
      )
    )
    extended_peak_mapped_idx <- peak_unmapped_idx[S4Vectors::queryHits(
      extended_overlaps
    )]
    hit_matrix <- Matrix::sparseMatrix(
      i = c(
        basal_peak_mapped_idx,
        body_peak_mapped_idx,
        extended_peak_mapped_idx
      ),
      j = c(
        S4Vectors::subjectHits(basal_overlaps),
        S4Vectors::subjectHits(body_overlaps),
        S4Vectors::subjectHits(extended_overlaps)
      ),
      x = 1,
      dims = c(length(peaks), length(basal_reg))
    )
    rownames(hit_matrix) <- peak_all
    colnames(hit_matrix) <- c(basal_reg$gene_name)
  }

  return(hit_matrix)
}
