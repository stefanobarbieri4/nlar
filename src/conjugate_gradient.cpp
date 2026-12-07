#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

template <typename MatrixType>
Rcpp::List cg_impl(
    const MatrixType& A,
    const Eigen::Map<Eigen::VectorXd>& b,
    const Eigen::Map<Eigen::VectorXd>& x0,
    double rtol,
    double atol,
    int max_iter
) {
  const Eigen::Index n = b.size();
  const double b_norm = b.norm();

  std::vector<double> residuals;
  residuals.reserve(std::min<Eigen::Index>(max_iter, n) + 1);

  if (b_norm == 0.0) {
    residuals.push_back(0.0);
    return Rcpp::List::create(
      Rcpp::Named("x") = Eigen::VectorXd::Zero(n),
      Rcpp::Named("converged") = true,
      Rcpp::Named("status") = "converged",
      Rcpp::Named("iterations") = 0,
      Rcpp::Named("residuals") = residuals
    );
  }

  Eigen::VectorXd x = x0;
  Eigen::VectorXd r = b - A * x;
  Eigen::VectorXd p = r;
  Eigen::VectorXd Ap(n);

  double rs_norm = r.squaredNorm();
  double r_norm = std::sqrt(rs_norm);
  residuals.push_back(r_norm);

  const double tol = std::max(rtol * b_norm, atol);

  int k = 0;
  std::string status;

  while (true) {
    if (r_norm <= tol) {
      status = "converged";
      break;
    }

    if (k >= max_iter) {
      status = "max_iter";
      break;
    }

    Ap.noalias() = A * p;
    const double pAp = p.dot(Ap);

    if (pAp <= 0.0) {
      status = "breakdown";
      break;
    }

    const double alpha = rs_norm / pAp;

    x += alpha * p;
    r -= alpha * Ap;

    const double rs_norm_new = r.squaredNorm();
    r_norm = std::sqrt(rs_norm_new);
    residuals.push_back(r_norm);

    p = r + (rs_norm_new / rs_norm) * p;
    rs_norm = rs_norm_new;
    k++;
  }

  return Rcpp::List::create(
    Rcpp::Named("x") = x,
    Rcpp::Named("converged") = (status == "converged"),
    Rcpp::Named("status") = status,
    Rcpp::Named("iterations") = k,
    Rcpp::Named("residuals") = residuals
  );
}

// [[Rcpp::export]]
Rcpp::List cg_sparse(
    const Eigen::Map<Eigen::SparseMatrix<double>>& A,,
    const Eigen::Map<Eigen::VectorXd>& b,
    const Eigen::Map<Eigen::VectorXd>& x0,
    double rtol = 1e-5,
    double atol = 0.0,
    int max_iter = 1000
) {
  return cg_impl(A, b, x0, rtol, atol, max_iter);
}

// [[Rcpp::export]]
Rcpp::List cg_dense(
    const Eigen::Map<Eigen::MatrixXd>& A,
    const Eigen::Map<Eigen::VectorXd>& b,
    const Eigen::Map<Eigen::VectorXd>& x0,
    double rtol = 1e-5,
    double atol = 0.0,
    int max_iter = 1000
) {
  return cg_impl(A, b, x0, rtol, atol, max_iter);
}
