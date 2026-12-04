// author: Danila "akshin_" Axyonov

#include <utility>
#include <cmath>
#include <algorithm>
#include <stdexcept>

template <typename LinearSolverType>
NewtonSolver<LinearSolverType>::NewtonSolver(
    const Problem& problem,
    LinearSolverType&& linear_solver,
    double alpha,
    int max_iterations,
    double eps) : problem(problem),
                  linear_solver(std::move(linear_solver)),
                  alpha(alpha),
                  max_iterations(max_iterations),
                  eps(eps)
{
    if (not std::isfinite(alpha) or alpha <= 0. or 1. < alpha)
        throw std::invalid_argument("Invalid Newton damping parameter");
    if (max_iterations <= 0)
        throw std::invalid_argument("Invalid maximum number of Newton iterations");
    if (not std::isfinite(eps) or eps <= 0.)
        throw std::invalid_argument("Invalid Newton tolerance");
}

template <typename LinearSolverType>
Eigen::VectorXd NewtonSolver<LinearSolverType>::solve(const Eigen::VectorXd& theta_0) {
    Eigen::VectorXd theta = theta_0;
    if (not theta.allFinite())
        throw std::invalid_argument("Initial guess contains non-finite values");
    Eigen::VectorXd F = problem.residual(theta);

    const double F_0_norm = F.norm();
    if (not std::isfinite(F_0_norm))
        throw std::runtime_error("Initial residual is not finite");
    const double scale = std::max(1., F_0_norm);
    const double threshold = eps * scale;

    for (int iteration = 0; iteration <= max_iterations; ++iteration) {
        const double F_norm = F.norm();
        if (not std::isfinite(F_norm))
            throw std::runtime_error("Residual is not finite");
        if (F_norm <= threshold)
            return theta;

        if (iteration == max_iterations)
            break;



        const Eigen::SparseMatrix<double> J = problem.jacobian(theta);

        linear_solver.compute(J);
        if (linear_solver.info() != Eigen::Success)
            throw std::runtime_error("Failed to compute linear solver");

        const Eigen::VectorXd dtheta = linear_solver.solve(-F);
        if (linear_solver.info() != Eigen::Success)
            throw std::runtime_error("Failed to solve linear system");
        if (theta.size() != dtheta.size())
            throw std::runtime_error("Invalid Newton correction size");
        if (not dtheta.allFinite())
            throw std::runtime_error("Newton correction is not finite");



        theta += alpha * dtheta;
        if (not theta.allFinite())
            throw std::runtime_error("");
        F = problem.residual(theta);
    }

    throw std::runtime_error("Newton method did not converge");
}
