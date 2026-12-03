// author: Danila "akshin_" Axyonov

#pragma once

#include <Eigen/Core>
#include <Eigen/Sparse>

struct LinearSolver {
    virtual ~LinearSolver() = default;

    virtual Eigen::VectorXd solve(const Eigen::SparseMatrix<double>& A, const Eigen::VectorXd& b) const = 0;
};
