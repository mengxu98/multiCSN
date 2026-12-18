#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix sparse_candidate_crossprod(
    const Rcpp::NumericMatrix& design, const Rcpp::IntegerVector& pointers,
    const Rcpp::IntegerVector& rows, const Rcpp::NumericVector& values,
    const Rcpp::IntegerVector& columns, const Rcpp::List& candidates,
    const Rcpp::NumericVector& scales, const Rcpp::LogicalVector& variable,
    Rcpp::Nullable<Rcpp::NumericMatrix> design_t = R_NilValue
) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
  const int n_cells = design.nrow();
  const int n_regulators = design.ncol();
  const int n_columns = columns.size();
  const int n_response = pointers.size() - 1;
  if (candidates.size() != n_columns || scales.size() != n_columns ||
      variable.size() != n_columns) {
    Rcpp::stop("Invalid candidate cross-product dimensions.");
  }
  Rcpp::NumericMatrix result(n_regulators, n_columns);
  const int* cell_index = rows.begin();
  const double* response = values.begin();

  if (design_t.isNotNull()) {
    Rcpp::NumericMatrix dt(design_t);
    if (dt.nrow() == n_regulators && dt.ncol() == n_cells) {
      const double* dt_ptr = dt.begin();
      std::vector<int> reg_idx;
      std::vector<double> acc_dense(n_regulators, 0.0);
      std::vector<double> acc_sparse;
      reg_idx.reserve(n_regulators);
      acc_sparse.reserve(n_regulators);
      for (int j = 0; j < n_columns; ++j) {
        if (!variable[j]) continue;
        const int column = columns[j];
        if (column < 1 || column > n_response) {
          Rcpp::stop("Column indices must be within the sparse matrix.");
        }
        const int first = pointers[column - 1];
        const int last = pointers[column];
        const double scale = scales[j];
        const Rcpp::IntegerVector allowed = candidates[j];
        const int n_allowed = allowed.size();
        if (n_allowed == 0) continue;
        reg_idx.resize(n_allowed);
        for (int a = 0; a < n_allowed; ++a) {
          const int regulator = allowed[a];
          if (regulator < 1 || regulator > n_regulators) {
            Rcpp::stop("Candidate predictor indices must be unique and one-based.");
          }
          reg_idx[a] = regulator - 1;
        }
        if (first >= last) continue;
        double* cross = result.begin() + static_cast<R_xlen_t>(j) * n_regulators;
        if (n_allowed * 2 >= n_regulators) {
          std::fill(acc_dense.begin(), acc_dense.end(), 0.0);
          double* acc_ptr = acc_dense.data();
          for (int pos = first; pos < last; ++pos) {
            const double* col_c = dt_ptr + static_cast<size_t>(cell_index[pos]) * n_regulators;
            const double rval = response[pos];
            for (int r = 0; r < n_regulators; ++r) {
              acc_ptr[r] += col_c[r] * rval;
            }
          }
          for (int a = 0; a < n_allowed; ++a) {
            const int r = reg_idx[a];
            cross[r] = acc_ptr[r] / scale;
          }
        } else {
          acc_sparse.assign(n_allowed, 0.0);
          double* acc_ptr = acc_sparse.data();
          const int* idx_ptr = reg_idx.data();
          for (int pos = first; pos < last; ++pos) {
            const double* col_c = dt_ptr + static_cast<size_t>(cell_index[pos]) * n_regulators;
            const double rval = response[pos];
            for (int a = 0; a < n_allowed; ++a) {
              acc_ptr[a] += col_c[idx_ptr[a]] * rval;
            }
          }
          for (int a = 0; a < n_allowed; ++a) {
            cross[idx_ptr[a]] = acc_ptr[a] / scale;
          }
        }
      }
      return result;
    }
  }

  const double* predictor = design.begin();
  for (int j = 0; j < n_columns; ++j) {
    if (!variable[j]) continue;
    const int column = columns[j];
    if (column < 1 || column > n_response) {
      Rcpp::stop("Column indices must be within the sparse matrix.");
    }
    const int first = pointers[column - 1];
    const int last = pointers[column];
    const double scale = scales[j];
    const Rcpp::IntegerVector allowed = candidates[j];
    double* cross = result.begin() + static_cast<R_xlen_t>(j) * n_regulators;
    for (const int regulator : allowed) {
      if (regulator < 1 || regulator > n_regulators) {
        Rcpp::stop("Candidate predictor indices must be unique and one-based.");
      }
      const double* x = predictor + static_cast<R_xlen_t>(regulator - 1) * n_cells;
      double sum = 0.0;
      for (int pos = first; pos < last; ++pos) {
        sum += x[cell_index[pos]] * response[pos];
      }
      cross[regulator - 1] = sum / scale;
    }
  }
  return result;
}
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif

// [[Rcpp::export(rng = false)]]
Rcpp::S4 gather_sparse_block(
    Rcpp::IntegerVector pointers,
    Rcpp::IntegerVector indices,
    Rcpp::NumericVector values,
    Rcpp::IntegerVector selected,
    int n_rows
) {
  const int columns = selected.size();
  size_t total = 0;
  for (int column = 0; column < columns; ++column) {
    const int source = selected[column] - 1;
    total += pointers[source + 1] - pointers[source];
  }
  if (total > static_cast<size_t>(std::numeric_limits<int>::max())) {
    Rcpp::stop("Sparse block exceeds the compressed matrix index limit.");
  }
  Rcpp::IntegerVector output_indices(total);
  Rcpp::NumericVector output_values(total);
  Rcpp::IntegerVector output_pointers(columns + 1);
  int offset = 0;
  for (int column = 0; column < columns; ++column) {
    const int source = selected[column] - 1;
    const int start = pointers[source];
    const int length = pointers[source + 1] - start;
    std::copy_n(indices.begin() + start, length, output_indices.begin() + offset);
    std::copy_n(values.begin() + start, length, output_values.begin() + offset);
    offset += length;
    output_pointers[column + 1] = offset;
  }
  Rcpp::S4 block("dgCMatrix");
  block.slot("i") = output_indices;
  block.slot("p") = output_pointers;
  block.slot("x") = output_values;
  block.slot("Dim") = Rcpp::IntegerVector::create(n_rows, columns);
  return block;
}

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector positive_sparse_row(
    Rcpp::IntegerVector pointers, Rcpp::IntegerVector indices,
    Rcpp::NumericVector values, int row
) {
  std::vector<int> output;
  for (int pos = pointers[row - 1]; pos < pointers[row]; ++pos) {
    if (Rcpp::NumericVector::is_na(values[pos])) {
      output.push_back(NA_INTEGER);
    } else if (values[pos] > 0) {
      output.push_back(indices[pos] + 1);
    }
  }
  return Rcpp::wrap(output);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List batch_positive_sparse_rows(
    const Rcpp::IntegerVector& pointers, const Rcpp::IntegerVector& indices,
    const Rcpp::NumericVector& values, const Rcpp::IntegerVector& rows
) {
  const int m = rows.size();
  Rcpp::List out(m);
  const int* p_ptr = pointers.begin();
  const int* j_ptr = indices.begin();
  const double* x_ptr = values.begin();
  std::vector<int> buf;
  for (int i = 0; i < m; ++i) {
    const int row = rows[i];
    const int first = p_ptr[row - 1];
    const int last = p_ptr[row];
    buf.clear();
    buf.reserve(last - first);
    for (int pos = first; pos < last; ++pos) {
      const double v = x_ptr[pos];
      if (Rcpp::NumericVector::is_na(v)) {
        buf.push_back(NA_INTEGER);
      } else if (v > 0.0) {
        buf.push_back(j_ptr[pos] + 1);
      }
    }
    out[i] = Rcpp::wrap(buf);
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector sparse_candidate_union(
    Rcpp::IntegerVector domain_p, Rcpp::IntegerVector domain_j,
    Rcpp::NumericVector domain_x, Rcpp::IntegerVector gate_p,
    Rcpp::IntegerVector gate_j, Rcpp::NumericVector gate_x,
    Rcpp::IntegerVector gate_row, int row, int n_regulators
) {
  std::vector<unsigned char> selected(n_regulators, 0);
  for (int pos = domain_p[row - 1]; pos < domain_p[row]; ++pos) {
    if (Rcpp::NumericVector::is_na(domain_x[pos]) || domain_x[pos] == 0) continue;
    const int gate = gate_row[domain_j[pos]];
    if (gate == NA_INTEGER) continue;
    for (int inner = gate_p[gate - 1]; inner < gate_p[gate]; ++inner) {
      if (gate_x[inner] > 0) selected[gate_j[inner]] = 1;
    }
  }
  std::vector<int> output;
  for (int regulator = 0; regulator < n_regulators; ++regulator) {
    if (selected[regulator]) output.push_back(regulator + 1);
  }
  return Rcpp::wrap(output);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List batch_sparse_candidate_unions(
    const Rcpp::IntegerVector& domain_p, const Rcpp::IntegerVector& domain_j,
    const Rcpp::NumericVector& domain_x, const Rcpp::IntegerVector& gate_p,
    const Rcpp::IntegerVector& gate_j, const Rcpp::NumericVector& gate_x,
    const Rcpp::IntegerVector& gate_row, const Rcpp::IntegerVector& gene_positions,
    const Rcpp::IntegerVector& self_of, const Rcpp::NumericVector& target_detected,
    const Rcpp::NumericVector& tf_detected, int min_detected,
    const Rcpp::IntegerVector& indices, int n_regulators
) {
  const int m = indices.size();
  Rcpp::List out(m);
  const int* dp = domain_p.begin();
  const int* dj = domain_j.begin();
  const double* dx = domain_x.begin();
  const int* gp = gate_p.begin();
  const int* gj = gate_j.begin();
  const double* gx = gate_x.begin();
  const int* gr = gate_row.begin();
  const bool check_det = min_detected > 0;
  std::vector<unsigned char> tf_ok(n_regulators, 1);
  if (check_det && tf_detected.size() == n_regulators) {
    for (int r = 0; r < n_regulators; ++r) {
      tf_ok[r] = (tf_detected[r] >= static_cast<double>(min_detected)) ? 1 : 0;
    }
  }
  std::vector<int> seen(n_regulators, 0);
  int gen = 0;
  std::vector<int> buf;
  buf.reserve(n_regulators);
  for (int i = 0; i < m; ++i) {
    const int t_idx = indices[i] - 1;
    if (check_det && target_detected[t_idx] < static_cast<double>(min_detected)) {
      out[i] = Rcpp::IntegerVector(0);
      continue;
    }
    const int gene_row = gene_positions[t_idx];
    if (gene_row == NA_INTEGER) {
      out[i] = Rcpp::IntegerVector(0);
      continue;
    }
    ++gen;
    const int self_val = self_of[t_idx];
    const int self_zero = (self_val == NA_INTEGER) ? -1 : (self_val - 1);
    int min_r = n_regulators;
    int max_r = -1;
    for (int pos = dp[gene_row - 1]; pos < dp[gene_row]; ++pos) {
      const double dv = dx[pos];
      if (Rcpp::NumericVector::is_na(dv) || dv == 0.0) continue;
      const int gate = gr[dj[pos]];
      if (gate == NA_INTEGER) continue;
      for (int inner = gp[gate - 1]; inner < gp[gate]; ++inner) {
        if (gx[inner] > 0.0) {
          const int r = gj[inner];
          seen[r] = gen;
          if (r < min_r) min_r = r;
          if (r > max_r) max_r = r;
        }
      }
    }
    buf.clear();
    if (max_r >= min_r) {
      for (int r = min_r; r <= max_r; ++r) {
        if (seen[r] == gen && r != self_zero && tf_ok[r]) {
          buf.push_back(r + 1);
        }
      }
    }
    out[i] = Rcpp::wrap(buf);
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
Rcpp::List filter_affine_aliases_cpp(
    const Rcpp::NumericMatrix& xty,
    const Rcpp::List& candidates,
    int n_obs,
    double tolerance = 1e-10
) {
  const int n_reg = xty.nrow();
  const int m = candidates.size();
  const double* xty_ptr = xty.begin();
  const double denom = static_cast<double>(n_obs - 1);
  const double thresh = 1.0 - tolerance;
  Rcpp::List out(m);
  std::vector<int> kept;
  for (int j = 0; j < m; ++j) {
    const Rcpp::IntegerVector cand = candidates[j];
    const int k = cand.size();
    if (k == 0) {
      out[j] = cand;
      continue;
    }
    const double* col = xty_ptr + static_cast<size_t>(j) * n_reg;
    bool any_dropped = false;
    for (int i = 0; i < k; ++i) {
      const int r = cand[i] - 1;
      const double cor = std::fabs(col[r]) / denom;
      if (std::isfinite(cor) && cor >= thresh) {
        any_dropped = true;
        break;
      }
    }
    if (!any_dropped) {
      out[j] = cand;
      continue;
    }
    kept.clear();
    kept.reserve(k);
    for (int i = 0; i < k; ++i) {
      const int r = cand[i] - 1;
      const double cor = std::fabs(col[r]) / denom;
      if (!(std::isfinite(cor) && cor >= thresh)) {
        kept.push_back(cand[i]);
      }
    }
    out[j] = Rcpp::wrap(kept);
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
Rcpp::List batch_region_gene_candidates(
    const Rcpp::IntegerVector& domain_p,
    const Rcpp::IntegerVector& domain_j,
    const Rcpp::NumericVector& domain_x,
    const Rcpp::IntegerVector& domain_to_peak_row,
    const Rcpp::IntegerVector& genes_to_domain_row,
    const Rcpp::LogicalVector& peak_variable
) {
  const int n_features = genes_to_domain_row.size();
  Rcpp::List all_cands(n_features);
  Rcpp::CharacterVector all_status(n_features, "no_domain_peak");
  Rcpp::IntegerVector all_ncand(n_features, 0);
  Rcpp::IntegerVector first_peak(n_features, NA_INTEGER);
  Rcpp::IntegerVector last_peak(n_features, NA_INTEGER);
  const int* dp = domain_p.begin();
  const int* dj = domain_j.begin();
  const double* dx = domain_x.begin();
  const int* d2p = domain_to_peak_row.begin();
  const int* g2d = genes_to_domain_row.begin();
  const int* pvar = peak_variable.begin();
  std::vector<int> rows;
  for (int t = 0; t < n_features; ++t) {
    const int drow = g2d[t];
    if (drow == NA_INTEGER) continue;
    const int first = dp[drow - 1];
    const int last = dp[drow];
    bool any_peak = false;
    rows.clear();
    for (int pos = first; pos < last; ++pos) {
      if (dx[pos] == 0.0) continue;
      const int pr = d2p[dj[pos]];
      if (pr == NA_INTEGER) continue;
      any_peak = true;
      if (pvar[pr - 1] == TRUE) {
        rows.push_back(pr);
      }
    }
    if (!any_peak) continue;
    if (rows.empty()) {
      all_status[t] = "no_variable_domain_peak";
      continue;
    }
    std::sort(rows.begin(), rows.end());
    rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
    all_cands[t] = Rcpp::wrap(rows);
    all_ncand[t] = static_cast<int>(rows.size());
    first_peak[t] = rows.front();
    last_peak[t] = rows.back();
  }
  return Rcpp::List::create(
    Rcpp::Named("cands") = all_cands,
    Rcpp::Named("status") = all_status,
    Rcpp::Named("ncand") = all_ncand,
    Rcpp::Named("first_peak") = first_peak,
    Rcpp::Named("last_peak") = last_peak
  );
}

// [[Rcpp::export(rng = false)]]
Rcpp::List csr_row_stats(
    const Rcpp::IntegerVector& pointers,
    const Rcpp::NumericVector& values,
    const Rcpp::IntegerVector& rows,
    int n_obs
) {
  const int m = rows.size();
  Rcpp::NumericVector means(m);
  Rcpp::NumericVector scales(m);
  Rcpp::LogicalVector valid(m);
  const int* p_ptr = pointers.begin();
  const double* x_ptr = values.begin();
  const double inv_n = 1.0 / static_cast<double>(n_obs);
  const double inv_nm1 = 1.0 / static_cast<double>(n_obs - 1);
  for (int i = 0; i < m; ++i) {
    const int r = rows[i] - 1;
    const int first = p_ptr[r];
    const int last = p_ptr[r + 1];
    double s1 = 0.0;
    double s2 = 0.0;
    for (int pos = first; pos < last; ++pos) {
      const double v = x_ptr[pos];
      s1 += v;
      s2 += v * v;
    }
    const double mu = s1 * inv_n;
    const double css = std::max(0.0, s2 - static_cast<double>(n_obs) * mu * mu);
    const double sc = std::sqrt(css * inv_nm1);
    means[i] = mu;
    scales[i] = sc;
    valid[i] = (std::isfinite(sc) && sc > 0.0);
  }
  return Rcpp::List::create(
    Rcpp::Named("means") = means,
    Rcpp::Named("scales") = scales,
    Rcpp::Named("valid") = valid
  );
}

// [[Rcpp::export(rng = false)]]
Rcpp::List sparse_region_gene_gram_xty(
    const Rcpp::IntegerVector& peak_p,
    const Rcpp::IntegerVector& peak_j,
    const Rcpp::NumericVector& peak_x,
    const Rcpp::IntegerVector& gene_p,
    const Rcpp::IntegerVector& gene_j,
    const Rcpp::NumericVector& gene_x,
    const Rcpp::IntegerVector& u_peaks,
    const Rcpp::IntegerVector& y_rows,
    const Rcpp::NumericVector& u_means,
    const Rcpp::NumericVector& u_scales,
    const Rcpp::NumericVector& y_means,
    const Rcpp::NumericVector& y_scales,
    int n_obs
) {
  const int u = u_peaks.size();
  const int m = y_rows.size();
  Rcpp::NumericMatrix gram(u, u);
  Rcpp::NumericMatrix xty(u, m);
  double* g_ptr = gram.begin();
  double* c_ptr = xty.begin();
  const int* pp = peak_p.begin();
  const int* pj = peak_j.begin();
  const double* px = peak_x.begin();
  const int* gp = gene_p.begin();
  const int* gj = gene_j.begin();
  const double* gx = gene_x.begin();
  const double dn = static_cast<double>(n_obs);
  const double diag_val = static_cast<double>(n_obs - 1);

  std::vector<double> work(n_obs, 0.0);
  std::vector<int> p_first(u), p_last(u);
  for (int i = 0; i < u; ++i) {
    const int pr = u_peaks[i] - 1;
    p_first[i] = pp[pr];
    p_last[i] = pp[pr + 1];
  }
  std::vector<int> g_first(m), g_last(m);
  for (int g = 0; g < m; ++g) {
    const int gr = y_rows[g] - 1;
    g_first[g] = gp[gr];
    g_last[g] = gp[gr + 1];
  }

  for (int i = 0; i < u; ++i) {
    const int f_i = p_first[i];
    const int l_i = p_last[i];
    for (int pos = f_i; pos < l_i; ++pos) {
      work[pj[pos]] = px[pos];
    }
    const double mui = u_means[i];
    const double inv_sci = 1.0 / u_scales[i];
    g_ptr[static_cast<size_t>(i) * u + i] = diag_val;
    for (int j = i + 1; j < u; ++j) {
      const int f_j = p_first[j];
      const int l_j = p_last[j];
      double dot = 0.0;
      for (int pos = f_j; pos < l_j; ++pos) {
        dot += work[pj[pos]] * px[pos];
      }
      const double val = (dot - dn * mui * u_means[j]) * (inv_sci / u_scales[j]);
      g_ptr[static_cast<size_t>(j) * u + i] = val;
      g_ptr[static_cast<size_t>(i) * u + j] = val;
    }
    for (int g = 0; g < m; ++g) {
      const int f_g = g_first[g];
      const int l_g = g_last[g];
      double dot = 0.0;
      for (int pos = f_g; pos < l_g; ++pos) {
        dot += work[gj[pos]] * gx[pos];
      }
      c_ptr[static_cast<size_t>(g) * u + i] = (dot - dn * mui * y_means[g]) * (inv_sci / y_scales[g]);
    }
    for (int pos = f_i; pos < l_i; ++pos) {
      work[pj[pos]] = 0.0;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("gram") = gram,
    Rcpp::Named("xty") = xty
  );
}
