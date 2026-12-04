// author: Danila "akshin_" Axyonov

#include "Problem.hpp"

#include <cmath>
#include <vector>
#include <stdexcept>

Problem::Problem(const Grid& grid, double delta) : grid(grid), delta(delta) {
    if (not std::isfinite(delta) or delta < 0.)
        throw std::invalid_argument("Invalid Frank-Kamenetsky parameter");
}

Eigen::VectorXd Problem::residual(const Eigen::VectorXd& theta) const {
    if (theta.size() != grid.num_unknowns)
        throw std::invalid_argument("Invalid solution vector size");

    Eigen::VectorXd F(grid.num_unknowns);

    for (int i = 0; i < grid.Nr; ++i) {
        const double b = (i ? grid.b(i) : 0.);

        for (int j = 1; j < grid.Nz; ++j) {
            const int k = grid.index(i, j);
            const double u = theta[k];

            double radial;
            if (not i) {
                const double ur = theta[grid.index(1, j)];
                radial = 4. * grid.ar * (ur - u);
            } else { // i > 0
                const double ul = theta[grid.index(i - 1, j)],
                             ur = i + 1 < grid.Nr
                                ? theta[grid.index(i + 1, j)]
                                : 0.;
                radial = grid.ar * (ur - 2. * u + ul)
                       + b * (ur - ul);
            }

            const double ud = 1 <= j - 1
                            ? theta[grid.index(i, j - 1)]
                            : 0.,
                         uu = j + 1 < grid.Nz
                            ? theta[grid.index(i, j + 1)]
                            : 0.;
            const double vertical = grid.az * (uu - 2. * u + ud);

            const double nonlinear = delta * std::exp(u);

            F[k] = radial + vertical + nonlinear;
        }
    }

    return F;
}

Eigen::SparseMatrix<double> Problem::jacobian(const Eigen::VectorXd& theta) const {
    if (theta.size() != grid.num_unknowns)
        throw std::invalid_argument("Invalid solution vector size");

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(5 * grid.num_unknowns);

    for (int i = 0; i < grid.Nr; ++i) {
        const double b = (i ? grid.b(i) : 0.);

        for (int j = 1; j < grid.Nz; ++j) {
            const int k = grid.index(i, j);

            if (not i) {
                triplets.emplace_back(
                    k,
                    grid.index(1, j),
                    4. * grid.ar
                );
            } else { // i > 0
                triplets.emplace_back(
                    k,
                    grid.index(i - 1, j),
                    grid.ar - b
                );
                if (i + 1 < grid.Nr)
                    triplets.emplace_back(
                        k,
                        grid.index(i + 1, j),
                        grid.ar + b
                    );
            }

            if (1 <= j - 1)
                triplets.emplace_back(
                    k,
                    grid.index(i, j - 1),
                    grid.az
                );
            if (j + 1 < grid.Nz)
                triplets.emplace_back(
                    k,
                    grid.index(i, j + 1),
                    grid.az
                );

            const double u = theta[k];
            const double J_k_k = -2. * ((i ? 1. : 2.) * grid.ar + grid.az)
                               + delta * std::exp(u);
            triplets.emplace_back(
                k,
                k,
                J_k_k
            );
        }
    }

    Eigen::SparseMatrix<double> J(grid.num_unknowns, grid.num_unknowns);
    J.setFromTriplets(triplets.begin(), triplets.end());

    return J;
}
