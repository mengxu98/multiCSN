#include <RcppArmadillo.h>
#include <algorithm>
#include <cstdint>
#include <memory>
#include <unordered_map>

namespace {

struct Layout {
  std::vector<arma::uword> start;
  std::vector<arma::uword> pos;
};

Layout build_layout(const R_xlen_t n0, const arma::uword n, SEXP rows) {
  Layout layout;
  if (rows == R_NilValue) {
    if ((R_xlen_t)n != n0) Rcpp::stop("Basis rows must match the matrix rows when no row selection is given.");
    layout.start.resize(n0 + 1);
    for (R_xlen_t i = 0; i <= n0; ++i) layout.start[i] = (arma::uword)i;
    layout.pos.resize(n);
    for (arma::uword t = 0; t < n; ++t) layout.pos[t] = t;
    return layout;
  }
  Rcpp::IntegerVector selection(rows);
  if ((R_xlen_t)selection.size() != (R_xlen_t)n) Rcpp::stop("The row selection must have one entry per basis row.");
  std::vector<arma::uword> count(n0, 0);
  for (R_xlen_t t = 0; t < selection.size(); ++t) {
    const int value = selection[t];
    if (value < 1 || value > (int)n0) Rcpp::stop("The row selection is out of range.");
    ++count[value - 1];
  }
  layout.start.resize(n0 + 1);
  layout.start[0] = 0;
  for (R_xlen_t i = 0; i < n0; ++i) layout.start[i + 1] = layout.start[i] + count[i];
  layout.pos.resize(n);
  std::vector<arma::uword> fill(layout.start.begin(), layout.start.end() - 1);
  for (R_xlen_t t = 0; t < selection.size(); ++t) {
    const arma::uword i = (arma::uword)(selection[t] - 1);
    layout.pos[fill[i]++] = (arma::uword)t;
  }
  return layout;
}

struct Column {
  bool usable = false;
  double mean = 0., spread = 0., total = 0.;
  std::vector<int> rows;
  std::vector<double> values;
  std::vector<double> time_sum;
  std::vector<double> product;
  std::vector<double> square;
};

struct Pair {
  double gram = 0.;
  std::vector<double> weighted;
};

class Store {
 public:
  Store(const arma::uword n, const arma::uword d, const Layout& layout, const arma::mat& basis_t,
        const arma::mat& product_basis, const int* p, const int* index, const double* value)
      : n_(n), d_(d), layout_(layout), basis_t_(basis_t), product_(product_basis.memptr()),
        p_(p), index_(index), value_(value) {}

  std::size_t column(const int number) {
    auto found = position_.find(number);
    if (found != position_.end()) return found->second;
    columns_.push_back(std::unique_ptr<Column>(new Column(build(number))));
    const std::size_t place = columns_.size() - 1;
    position_.emplace(number, place);
    return place;
  }

  const Column& column_at(const std::size_t place) const { return *columns_[place]; }

  const Pair& pair(const std::size_t a, const std::size_t b) {
    const std::uint64_t key = (std::uint64_t)std::min(a, b) << 32 | (std::uint64_t)std::max(a, b);
    auto found = pairs_.find(key);
    if (found == pairs_.end()) found = pairs_.emplace(key, build_pair(*columns_[a], *columns_[b])).first;
    return found->second;
  }

 private:
  double multiplicity(const int row) const {
    return (double)(layout_.start[row + 1] - layout_.start[row]);
  }
  const double* node(const int row) const { return basis_t_.colptr(layout_.pos[layout_.start[row]]); }

  Column build(const int number) const {
    Column column;
    std::vector<std::pair<int, double>> entries;
    for (int i = p_[number]; i < p_[number + 1]; ++i) entries.emplace_back(index_[i], value_[i]);
    std::sort(entries.begin(), entries.end(), [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
      return a.first < b.first;
    });
    column.rows.reserve(entries.size());
    column.values.reserve(entries.size());
    for (const auto& entry : entries) {
      if (!std::isfinite(entry.second)) return column;
      column.rows.push_back(entry.first);
      column.values.push_back(entry.second);
    }
    double sum = 0., weight = 0.;
    for (std::size_t q = 0; q < column.rows.size(); ++q) {
      const double times = multiplicity(column.rows[q]);
      sum += column.values[q] * times;
      weight += times;
    }
    const double mean = sum / (double)n_;
    double squares = ((double)n_ - weight) * mean * mean;
    for (std::size_t q = 0; q < column.rows.size(); ++q) {
      const double value = column.values[q] - mean;
      squares += value * value * multiplicity(column.rows[q]);
    }
    const double spread = std::sqrt(squares / ((double)n_ - 1.));
    if (!std::isfinite(spread) || spread <= 0.) return column;
    column.usable = true;
    column.mean = mean;
    column.spread = spread;
    column.total = sum;
    column.time_sum.assign(d_, 0.);
    const arma::uword dd = d_ * d_;
    column.product.assign(dd, 0.);
    column.square.assign(dd, 0.);
    for (std::size_t q = 0; q < column.rows.size(); ++q) {
      const int row = column.rows[q];
      const double times = multiplicity(row);
      if (times == 0.) continue;
      const double value = column.values[q] * times;
      const double squared = column.values[q] * value;
      const double* values = node(row);
      const double* products = product_ + layout_.pos[layout_.start[row]] * dd;
      for (arma::uword l = 0; l < d_; ++l) column.time_sum[l] += value * values[l];
      for (arma::uword j = 0; j < d_; ++j) {
        for (arma::uword l = 0; l <= j; ++l) {
          const std::size_t at = l * d_ + j;
          column.product[at] += value * products[at];
          column.square[at] += squared * products[at];
        }
      }
    }
    for (arma::uword j = 0; j < d_; ++j) {
      for (arma::uword l = 0; l < j; ++l) {
        column.product[j * d_ + l] = column.product[l * d_ + j];
        column.square[j * d_ + l] = column.square[l * d_ + j];
      }
    }
    return column;
  }

  Pair build_pair(const Column& left, const Column& right) const {
    Pair pair;
    pair.weighted.assign(d_, 0.);
    std::size_t i = 0, j = 0;
    while (i < left.rows.size() && j < right.rows.size()) {
      if (left.rows[i] < right.rows[j]) {
        ++i;
      } else if (left.rows[i] > right.rows[j]) {
        ++j;
      } else {
        const int row = left.rows[i];
        const double times = multiplicity(row);
        if (times > 0.) {
          const double product = left.values[i] * right.values[j] * times;
          pair.gram += product;
          const double* values = node(row);
          for (arma::uword l = 0; l < d_; ++l) pair.weighted[l] += product * values[l];
        }
        ++i;
        ++j;
      }
    }
    return pair;
  }

  arma::uword n_, d_;
  const Layout& layout_;
  const arma::mat& basis_t_;
  const double* product_;
  const int* p_;
  const int* index_;
  const double* value_;
  std::vector<std::unique_ptr<Column>> columns_;
  std::unordered_map<int, std::size_t> position_;
  std::unordered_map<std::uint64_t, Pair> pairs_;
};

}  // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix within_state_dynamics_block_cpp(
    Rcpp::S4 predictors, Rcpp::S4 response,
    const Rcpp::IntegerVector& regulators, const Rcpp::IntegerVector& targets,
    const Rcpp::IntegerVector& offsets, const arma::mat& basis,
    const arma::mat& grid_basis, SEXP rows = R_NilValue,
    const double tolerance = 0.0
) {
  const Rcpp::IntegerVector px = predictors.slot("p");
  const Rcpp::IntegerVector ix = predictors.slot("i");
  const Rcpp::NumericVector vx = predictors.slot("x");
  const Rcpp::IntegerVector py = response.slot("p");
  const Rcpp::IntegerVector iy = response.slot("i");
  const Rcpp::NumericVector vy = response.slot("x");
  const Rcpp::IntegerVector dimensions = predictors.slot("Dim");
  const Rcpp::IntegerVector response_dimensions = response.slot("Dim");
  const int* pp = px.begin();
  const int* ip = ix.begin();
  const double* xp = vx.begin();
  const int* rp = py.begin();
  const int* ri = iy.begin();
  const double* rx = vy.begin();
  const R_xlen_t n0 = dimensions[0];
  const R_xlen_t n_pred_cols = dimensions[1];
  const R_xlen_t n_resp_rows = response_dimensions[0];
  const R_xlen_t n_resp_cols = response_dimensions[1];
  if (n_resp_rows != n0) {
    Rcpp::stop("`predictors` and `response` must have the same number of rows (cells).");
  }
  const arma::uword n = basis.n_rows;
  const arma::uword d = basis.n_cols;
  if (n < 2 || d < 1) {
    Rcpp::stop("`basis` must have at least 2 rows and 1 column.");
  }
  const R_xlen_t edges = regulators.size();
  const arma::uword q0 = d + 1;
  if (grid_basis.n_rows < 2 || grid_basis.n_cols != q0) {
    Rcpp::stop("`grid_basis` must have at least 2 rows and `ncol(basis) + 1` columns.");
  }
  if (offsets.size() != targets.size() + 1) {
    Rcpp::stop("`offsets` length must equal `length(targets) + 1`.");
  }
  for (R_xlen_t i = 0; i < regulators.size(); ++i) {
    if (regulators[i] < 1 || regulators[i] > (int)n_pred_cols) {
      Rcpp::stop("Regulator column index out of range.");
    }
  }
  for (R_xlen_t i = 0; i < targets.size(); ++i) {
    if (targets[i] < 1 || targets[i] > (int)n_resp_cols) {
      Rcpp::stop("Target column index out of range.");
    }
  }
  const arma::uword dd = d * d;
  const arma::uword pairs = d * (d + 1) / 2;
  Rcpp::NumericMatrix result(edges, q0 + 12);
  std::fill(result.begin(), result.end(), NA_REAL);
  std::fill(result.column(q0 + 8).begin(), result.column(q0 + 8).end(), 1.);

  auto set_status = [&](const std::vector<int>& index, double code) {
    for (const int row : index) result(row, q0 + 8) = code;
  };
  auto ill_conditioned = [](const arma::mat& factor) {
    return factor.diag().min() < 1e-6;
  };
  const Layout layout = build_layout(n0, n, rows);
  auto multiplicity = [&](const int row) { return (double)(layout.start[row + 1] - layout.start[row]); };
  const arma::rowvec basis_total = arma::sum(basis, 0);
  const arma::mat basis_square = basis.t() * basis;
  arma::mat basis_t = basis.t();
  auto node = [&](const int row) { return basis_t.colptr(layout.pos[layout.start[row]]); };
  arma::mat product_basis(dd, n);
  for (arma::uword t = 0; t < n; ++t) {
    const double* values = basis_t.colptr(t);
    for (arma::uword j = 0; j < d; ++j)
      for (arma::uword l = 0; l < d; ++l) product_basis(l * d + j, t) = values[l] * values[j];
  }
  Store store(n, d, layout, basis_t, product_basis, pp, ip, xp);

  for (R_xlen_t group = 0; group + 1 < offsets.size(); ++group) {
    const int from = offsets[group];
    const int to = offsets[group + 1];
    const int target = targets[group] - 1;
    std::vector<std::pair<int, double>> measured;
    for (int i = rp[target]; i < rp[target + 1]; ++i) {
      if (!std::isfinite(rx[i])) break;
      measured.emplace_back((int)ri[i], rx[i]);
    }
    if (measured.size() != (std::size_t)(rp[target + 1] - rp[target])) continue;
    if (!std::is_sorted(measured.begin(), measured.end(), [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
          return a.first < b.first;
        }))
      std::sort(measured.begin(), measured.end(), [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
        return a.first < b.first;
      });
    double sum = 0., weight = 0.;
    for (const auto& entry : measured) {
      sum += entry.second * multiplicity(entry.first);
      weight += multiplicity(entry.first);
    }
    const double mean = sum / (double)n;
    double squares = ((double)n - weight) * mean * mean;
    for (const auto& entry : measured) {
      const double value = entry.second - mean;
      squares += value * value * multiplicity(entry.first);
    }
    const double spread = std::sqrt(squares / ((double)n - 1.));
    if (!std::isfinite(spread) || spread <= 0.) continue;

    std::vector<int> index;
    std::vector<std::size_t> place;
    for (int row = from; row < to; ++row) {
      const std::size_t at = store.column(regulators[row] - 1);
      if (store.column_at(at).usable) {
        index.push_back(row);
        place.push_back(at);
      }
    }
    const arma::uword k = index.size();
    if (!k) continue;
    if (n <= k + 10) {
      set_status(index, 2.);
      continue;
    }
    std::vector<const Column*> model(k);
    for (arma::uword a = 0; a < k; ++a) model[a] = &store.column_at(place[a]);
    std::vector<const Pair*> between(k * k);
    for (arma::uword a = 0; a < k; ++a)
      for (arma::uword b = a; b < k; ++b) between[a * k + b] = between[b * k + a] = &store.pair(place[a], place[b]);

    arma::vec basis_response(d, arma::fill::zeros);
    arma::vec cross_total(k, arma::fill::zeros);
    arma::mat cross_time(k, d, arma::fill::zeros);
    for (const auto& entry : measured) {
      const double times = multiplicity(entry.first);
      if (times == 0.) continue;
      const double* values = node(entry.first);
      const double value = entry.second * times;
      for (arma::uword l = 0; l < d; ++l) basis_response[l] += value * values[l];
    }
    for (arma::uword a = 0; a < k; ++a) {
      const Column& column = *model[a];
      std::size_t i = 0, j = 0;
      while (i < column.rows.size() && j < measured.size()) {
        if (column.rows[i] < measured[j].first) ++i;
        else if (column.rows[i] > measured[j].first) ++j;
        else {
          const double times = multiplicity(column.rows[i]);
          if (times > 0.) {
            const double* values = node(column.rows[i]);
            const double product = column.values[i] * measured[j].second * times;
            cross_total[a] += product;
            for (arma::uword l = 0; l < d; ++l) cross_time(a, l) += product * values[l];
          }
          ++i;
          ++j;
        }
      }
    }

    const arma::uword m = q0 + k;
    arma::mat design(m, m);
    design(0, 0) = (double)n;
    for (arma::uword l = 0; l < d; ++l) {
      design(0, 1 + l) = design(1 + l, 0) = basis_total[l];
      for (arma::uword r = 0; r < d; ++r) design(1 + l, 1 + r) = basis_square(l, r);
    }
    for (arma::uword a = 0; a < k; ++a) {
      const Column& column = *model[a];
      design(0, q0 + a) = design(q0 + a, 0) = (column.total - (double)n * column.mean) / column.spread;
      for (arma::uword l = 0; l < d; ++l)
        design(1 + l, q0 + a) = design(q0 + a, 1 + l) = (column.time_sum[l] - basis_total[l] * column.mean) / column.spread;
      for (arma::uword b = a; b < k; ++b) {
        const Column& other = *model[b];
        design(q0 + a, q0 + b) = design(q0 + b, q0 + a) =
            (between[a * k + b]->gram - (double)n * column.mean * other.mean) / (column.spread * other.spread);
      }
    }
    arma::vec xy(m);
    const double response_total = (sum - (double)n * mean) / spread;
    xy[0] = response_total;
    for (arma::uword l = 0; l < d; ++l) xy[1 + l] = (basis_response[l] - basis_total[l] * mean) / spread;
    for (arma::uword a = 0; a < k; ++a)
      xy[q0 + a] = ((cross_total[a] - model[a]->mean * sum) / spread - model[a]->mean * response_total) / model[a]->spread;

    arma::mat upper;
    if (!arma::chol(upper, design) || ill_conditioned(upper)) {
      set_status(index, 3.);
      continue;
    }
    const arma::vec predictor_pivot = arma::square(arma::vec(upper.diag()).tail(k));
    const double static_fraction = predictor_pivot.min() / ((double)n - 1.);
    if (tolerance > 0. && static_fraction < tolerance) {
      set_status(index, 3.);
      continue;
    }
    const arma::mat upper_t = upper.t();
    const arma::vec static_beta = arma::solve(arma::trimatu(upper), arma::solve(arma::trimatl(upper_t), xy));
    const double rss = (double)(n - 1) - arma::dot(static_beta, xy);
    if (!std::isfinite(rss) || rss <= 1e-9) {
      set_status(index, 4.);
      continue;
    }

    std::vector<arma::mat> step(d);
    arma::mat adjustment(d, k);
    arma::mat score(d, k);
    for (arma::uword j = 0; j < d; ++j) {
      arma::mat products(m, k);
      const double node_total = basis_total[j];
      for (arma::uword i = 0; i < k; ++i) {
        const Column& column = *model[i];
        products(0, i) = (column.time_sum[j] - column.mean * node_total) / column.spread;
        for (arma::uword l = 0; l < d; ++l)
          products(1 + l, i) = (column.product[l * d + j] - basis_square(l, j) * column.mean) / column.spread;
        for (arma::uword a = 0; a < k; ++a) {
          const Column& other = *model[a];
          products(q0 + a, i) = (between[std::min(a, i) * k + std::max(a, i)]->weighted[j] - other.mean * column.time_sum[j] -
                                 column.mean * other.time_sum[j] + other.mean * column.mean * node_total) /
                                (other.spread * column.spread);
        }
      }
      step[j] = arma::solve(arma::trimatl(upper_t), products);
      const arma::mat coefficients = arma::solve(arma::trimatu(upper), step[j]);
      for (arma::uword i = 0; i < k; ++i) adjustment(j, i) = coefficients(q0 + i, i);
      for (arma::uword i = 0; i < k; ++i)
        score(j, i) = ((cross_time(i, j) - mean * model[i]->time_sum[j]) / spread - model[i]->mean * xy[1 + j]) /
                          model[i]->spread - arma::dot(static_beta, products.col(i));
    }

    arma::mat residual(pairs, k);
    arma::mat unprojected(d, k);
    arma::uword entry = 0;
    for (arma::uword j = 0; j < d; ++j) {
      for (arma::uword l = 0; l <= j; ++l) {
        const double weight_total = basis_square(l, j);
        for (arma::uword i = 0; i < k; ++i) {
          const Column& column = *model[i];
          const std::size_t at = l * d + j;
          const double total = (column.square[at] - 2. * column.mean * column.product[at] + column.mean * column.mean * weight_total) /
                               (column.spread * column.spread);
          double value = total;
          for (arma::uword q = 0; q < m; ++q) value -= step[j](q, i) * step[l](q, i);
          residual(entry, i) = value;
          if (j == l) unprojected(j, i) = total;
        }
        ++entry;
      }
    }

    for (arma::uword i = 0; i < k; ++i) {
      const int row = index[i];
      result(row, q0 + 8) = 5.;
      result(row, q0 + 10) = static_fraction;
      arma::mat local(d, d);
      entry = 0;
      for (arma::uword j = 0; j < d; ++j)
        for (arma::uword l = 0; l <= j; ++l) local(l, j) = local(j, l) = residual(entry++, i);
      arma::mat factor;
      if (!arma::chol(factor, local)) {
        result(row, q0 + 11) = 0.;
        continue;
      }
      const arma::vec fraction = arma::square(factor.diag()) / unprojected.col(i);
      const double local_fraction = fraction.is_finite() && unprojected.col(i).min() > 0. ? fraction.min() : 0.;
      result(row, q0 + 11) = local_fraction;
      if (ill_conditioned(factor) || (tolerance > 0. && local_fraction < tolerance)) continue;
      const arma::mat factor_t = factor.t();
      const arma::vec delta_beta = arma::solve(arma::trimatu(factor), arma::solve(arma::trimatl(factor_t), score.col(i)));
      arma::vec beta(q0);
      beta[0] = static_beta[q0 + i] - arma::dot(delta_beta, adjustment.col(i));
      beta.tail(d) = delta_beta;
      if (!beta.is_finite()) continue;
      const arma::vec curve = grid_basis * beta;
      const double gain = std::max(0., arma::dot(delta_beta, score.col(i)));
      const double dynamic_rss = std::max(rss - gain, 1e-9);
      for (arma::uword coefficient = 0; coefficient < q0; ++coefficient) result(row, coefficient) = beta[coefficient];
      result(row, q0) = curve[0];
      result(row, q0 + 1) = curve[curve.n_elem - 1];
      result(row, q0 + 2) = result(row, q0 + 1) - result(row, q0);
      result(row, q0 + 4) = curve.min();
      result(row, q0 + 5) = curve.max();
      result(row, q0 + 3) = result(row, q0 + 5) - result(row, q0 + 4);
      const arma::vec increments = arma::abs(arma::diff(curve));
      result(row, q0 + 6) = increments.index_max() + 1.;
      result(row, q0 + 7) = n * std::log(rss / dynamic_rss) - (double)d * std::log((double)n);
      result(row, q0 + 8) = 6.;
      result(row, q0 + 9) = static_beta[q0 + i];
    }
  }
  return result;
}
