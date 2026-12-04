// author: Danila "akshin_" Axyonov

#pragma once

#include "Problem.hpp"
#include <Eigen/Core>

template <typename LinearSolverType>
class NewtonSolver {
private:
    LinearSolverType linear_solver;

public:
    const Problem& problem;
    const double alpha; // damping parameter
    const int max_iterations;
    const double eps;

    explicit NewtonSolver(
        const Problem& problem,
        LinearSolverType&& linear_solver,
        double alpha = 1.,
        int max_iterations = 100,
        double eps = 1e-8);

    Eigen::VectorXd solve(const Eigen::VectorXd& theta_0);
};

#include "NewtonSolver.tpp"
