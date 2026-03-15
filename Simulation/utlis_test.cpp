#include <Rcpp.h>
using namespace Rcpp;

// ---------- helpers from your Hoeffding implementation ----------

// joint ranks with midranks for ties
static void jrank(const std::vector<double>& x,
                  const std::vector<double>& y,
                  std::vector<double>& rx,
                  std::vector<double>& ry,
                  std::vector<double>& rj) {
  const int n = (int)x.size();
  rx.assign(n, 0.0);
  ry.assign(n, 0.0);
  rj.assign(n, 0.0);
  for (int i = 0; i < n; ++i) {
    const double xi = x[i], yi = y[i];
    double rix = 1.0, riy = 1.0, ri = 1.0;
    for (int j = 0; j < n; ++j) if (j != i) {
      double cx = 0.0, cy = 0.0;
      if (x[j] <  xi) cx = 1.0;
      else if (x[j] == xi) cx = 0.5;
      if (y[j] <  yi) cy = 1.0;
      else if (y[j] == yi) cy = 0.5;
      rix += cx;
      riy += cy;
      ri  += cx * cy;
    }
    rx[i] = rix; ry[i] = riy; rj[i] = ri;
  }
}

// compute h = D/30 (and aad, maxad unused here)
static void hoeff_pair(const std::vector<double>& x,
                       const std::vector<double>& y,
                       double& h) {
  const int n = (int)x.size();
  std::vector<double> rx(n), ry(n), rji(n);
  jrank(x, y, rx, ry, rji);

  const double z = (double)n;
  double q = 0.0, r = 0.0, s = 0.0;

  for (int i = 0; i < n; ++i) {
    const double rxi = rx[i], ryi = ry[i], rj = rji[i];
    q += (rxi - 1.0) * (rxi - 2.0) * (ryi - 1.0) * (ryi - 2.0);
    r += (rxi - 2.0) * (ryi - 2.0) * (rj  - 1.0);
    s += (rj  - 1.0) * (rj  - 2.0);
  }

  h = ( q - 2.0*(z - 2.0)*r + (z - 2.0)*(z - 3.0)*s )
    / ( z * (z - 1.0) * (z - 2.0) * (z - 3.0) * (z - 4.0) );
}

// ---------- single-call API: Get_cum_P(Dist_x, Dist_y) ----------

// [[Rcpp::export]]
double Get_Dn_rcpp(const NumericMatrix& Dist_x,
                      const NumericMatrix& Dist_y) {
  const double SENT = 1e50;
  const int n = Dist_x.nrow();

  if (Dist_x.ncol() != n || Dist_y.nrow() != n || Dist_y.ncol() != n)
    stop("Dist_x and Dist_y must be square matrices of the same size.");

  double cum = 0.0;
  bool any_na = false;

  // For each i, compute D_i from (row i, excluding diagonal) and accumulate
  for (int i = 0; i < n; ++i) {
    std::vector<double> xv; xv.reserve(n - 1);
    std::vector<double> yv; yv.reserve(n - 1);

    for (int k = 0; k < n; ++k) {
      if (k == i) continue;
      double a = Dist_x(i, k);
      double b = Dist_y(i, k);

      // treat NA/NaN or sentinel >= 1e50 as missing, pairwise deletion
      if (Rcpp::NumericVector::is_na(a) || Rcpp::NumericVector::is_na(b))
        continue;
      if (a >= SENT || b >= SENT)
        continue;

      xv.push_back(a);
      yv.push_back(b);
    }

    const int m = (int)xv.size();
    if (m <= 4) {              // mirrors Get_Dn -> sentinel -> NA
      any_na = true;
      continue;
    }

    double h = NA_REAL;        // h = D/30
    hoeff_pair(xv, yv, h);

    if (!R_finite(h)) {        // if something degenerate happens
      any_na = true;
      continue;
    }

    cum += 30.0 * h;           // convert to D and accumulate
  }

  if (any_na) return NA_REAL;  // match R's sum(D) behavior without na.rm=TRUE
  return cum;
}
