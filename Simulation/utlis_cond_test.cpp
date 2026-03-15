#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
Rcpp::NumericVector compute_R_hat_rcpp(const Rcpp::List& Data,
                                           double h,
                                           const Rcpp::NumericVector& workgrid_p,
                                           const Rcpp::NumericMatrix& Dist_X,
                                           const Rcpp::NumericMatrix& Dist_Y) {
  using namespace Rcpp;

  int n = Data.size();
  int L = workgrid_p.size();
  NumericVector R_hat(n);

  for (int i = 0; i < n; ++i) {
    List Di = Data[i];
    NumericVector Xi = Di["X"];
    NumericVector Yi = Di["Y"];
    double Zi = Di["Z"];

    // Collect neighbors within bandwidth h
    std::vector<double> U, V, Z;
    U.reserve(n); V.reserve(n); Z.reserve(n);

    for (int j = 0; j < n; ++j) {
      double Zj = as<double>(as<List>(Data[j])["Z"]);
      if (std::abs(Zj - Zi) <= h) {
        double u_ij = Dist_X(i, j);
        double v_ij = Dist_Y(i, j);
        U.push_back(u_ij);
        V.push_back(v_ij);
        Z.push_back(Zj);
      }
    }

    if (U.empty()) {        // no neighbors => NA for this i
      R_hat[i] = NA_REAL;
      continue;
    }

    // Wrap into Rcpp vectors
    NumericVector Uv = wrap(U);
    NumericVector Vv = wrap(V);
    NumericVector Zv = wrap(Z);
    int m = Uv.size();

    // ----- Local-linear weights & design (shared for all fits at this z = Zi)
    NumericVector w(m), X2(m);
    for (int k = 0; k < m; ++k) {
      double zscaled = (Zv[k] - Zi) / h;
      double wk = (std::abs(zscaled) <= 1.0) ? 0.75 * (1.0 - zscaled * zscaled) : 0.0; // Epanechnikov
      w[k]  = wk;
      X2[k] = Zv[k] - Zi;
    }

    // XtWX (2x2): [sum w, sum w*X2; sum w*X2, sum w*X2^2]
    double XtWX00 = 0.0, XtWX01 = 0.0, XtWX11 = 0.0;
    for (int k = 0; k < m; ++k) {
      double wk = w[k];
      double x2 = X2[k];
      XtWX00 += wk;
      XtWX01 += wk * x2;
      XtWX11 += wk * x2 * x2;
    }
    double det = XtWX00 * XtWX11 - XtWX01 * XtWX01;

    // If singular, behave like your helpers: return 0 contribution
    if (det == 0.0) {
      R_hat[i] = 0.0;
      continue;
    }

    // (XtWX)^{-1} components needed for intercept beta0
    double inv00 = XtWX11 / det;
    double inv01 = -XtWX01 / det;

    // ----- Estimate F_{U,V|Z=z}(u,v) on grid (local-linear intercept)
    NumericMatrix Fz_XY(L, L);
    for (int gi = 0; gi < L; ++gi) {
      double u = workgrid_p[gi];
      for (int gj = 0; gj < L; ++gj) {
        double v = workgrid_p[gj];

        // y_k = 1{U<=u, V<=v}; Xty = [sum w*y, sum w*X2*y]
        double Xty0 = 0.0, Xty1 = 0.0;
        for (int k = 0; k < m; ++k) {
          double y = (Uv[k] <= u && Vv[k] <= v) ? 1.0 : 0.0;
          double wk = w[k];
          double x2 = X2[k];
          Xty0 += wk * y;
          Xty1 += wk * x2 * y;
        }
        double beta0 = inv00 * Xty0 + inv01 * Xty1;
        Fz_XY(gi, gj) = beta0;
      }
    }

    // ----- Estimate marginals F_{U|Z=z}(u) and F_{V|Z=z}(v)
    NumericVector Fz_X(L), Fz_Y(L);

    // Fz_X(u)
    for (int g = 0; g < L; ++g) {
      double u = workgrid_p[g];
      double Xty0 = 0.0, Xty1 = 0.0;
      for (int k = 0; k < m; ++k) {
        double y = (Uv[k] <= u) ? 1.0 : 0.0;
        double wk = w[k];
        double x2 = X2[k];
        Xty0 += wk * y;
        Xty1 += wk * x2 * y;
      }
      Fz_X[g] = inv00 * Xty0 + inv01 * Xty1;
    }

    // Fz_Y(v)
    for (int g = 0; g < L; ++g) {
      double v = workgrid_p[g];
      double Xty0 = 0.0, Xty1 = 0.0;
      for (int k = 0; k < m; ++k) {
        double y = (Vv[k] <= v) ? 1.0 : 0.0;
        double wk = w[k];
        double x2 = X2[k];
        Xty0 += wk * y;
        Xty1 += wk * x2 * y;
      }
      Fz_Y[g] = inv00 * Xty0 + inv01 * Xty1;
    }

    // ----- Integral of squared difference using finite differences of Fz_XY
    NumericMatrix dFz_XY(L, L);
    // ensure edges are zero (avoid NA propagation)
    for (int t = 0; t < L; ++t) {
      dFz_XY(0, t) = 0.0;
      dFz_XY(t, 0) = 0.0;
    }
    for (int gi = 1; gi < L; ++gi) {
      for (int gj = 1; gj < L; ++gj) {
        dFz_XY(gi, gj) = Fz_XY(gi, gj) - Fz_XY(gi - 1, gj)
        - Fz_XY(gi, gj - 1) + Fz_XY(gi - 1, gj - 1);
      }
    }

    double integral_value = 0.0;
    for (int gi = 0; gi < L; ++gi) {
      for (int gj = 0; gj < L; ++gj) {
        double diff = Fz_XY(gi, gj) - Fz_X[gi] * Fz_Y[gj];
        integral_value += diff * diff * dFz_XY(gi, gj);
      }
    }

    R_hat[i] = integral_value;
  }

  return R_hat;
}
