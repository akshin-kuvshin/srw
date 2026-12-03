// author: Danila "akshin_" Axyonov

#include "NewtonSolver.hpp"

NewtonSolver::NewtonSolver(
    const Problem& problem,
    const LinearSolver& linear_solver,
    double alpha,
    int max_iterations,
    double eps) : problem(problem),
                  linear_solver(linear_solver),
                  alpha(alpha),
                  max_iterations(max_iterations),
                  eps(eps)
{
    if (alpha <= 0. or 1. < alpha)
        throw std::invalid_argument("Invalid Newton damping parameter");
    if (max_iterations <= 0)
        throw std::invalid_argument("Invalid maximum number of Newton iterations");
    if (not std::isfinite(eps) or eps <= 0.)
        throw std::invalid_argument("Invalid Newton tolerance");
}

Eigen::VectorXd NewtonSolver::solve(const Eigen::VectorXd& theta_0) const {
    const double F_0_norm = problem.residual(theta_0).norm();
    if (not std::isfinite(F_0_norm))
        throw std::runtime_error("Initial residual is not finite");

    const double scale = std::max(1., F_0_norm);
    const double threshold = eps * scale;

    Eigen::VectorXd theta = theta_0;
    for (int iteration = 0; iteration <= max_iterations; ++iteration) {
        const Eigen::VectorXd F = problem.residual(theta);

        const double F_norm = F.norm();
        if (not std::isfinite(F_norm))
            throw std::runtime_error("Residual is not finite");
        if (F_norm <= threshold)
            return theta;

        if (iteration == max_iterations)
            break;

        const Eigen::SparseMatrix<double> J = problem.jacobian(theta);
        const Eigen::VectorXd dtheta = linear_solver.solve(J, -F);
        if (theta.size() != dtheta.size())
            throw std::runtime_error("Invalid Newton correction size");
        if (not dtheta.allFinite())
            throw std::runtime_error("Newton correction is not finite");
        theta += alpha * dtheta;
    }

    throw std::runtime_error("Newton method did not converge");
}
