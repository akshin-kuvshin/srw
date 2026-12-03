// author: Danila "akshin_" Axyonov

#pragma once

#include "Grid.hpp"
#include <Eigen/Core>
#include <Eigen/Sparse>

struct Problem {
    const Grid& grid;
    const double delta;

    Problem(const Grid& grid, double delta) : grid(grid), delta(delta) {}

    Eigen::VectorXd residual(const Eigen::VectorXd& theta) const;

    Eigen::SparseMatrix<double> jacobian(const Eigen::VectorXd& theta) const;
};
