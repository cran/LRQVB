// [[Rcpp::depends(RcppEigen)]]
#include <Rcpp.h>
#include <RcppEigen.h>

// 使用Rcpp命名空间
using namespace Rcpp;
using Eigen::MatrixXd;

// [[Rcpp::export]]
Eigen::MatrixXd eigen_matmul(Eigen::MatrixXd A, Eigen::MatrixXd B) {
  return A * B;
}

// [[Rcpp::export]]
Eigen::MatrixXd eigen_inv(Eigen::MatrixXd A) {
  return A.inverse();
}
