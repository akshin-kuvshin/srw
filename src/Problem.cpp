// author: Danila "akshin_" Axyonov

#include "Problem.hpp"

#include <vector>

Eigen::VectorXd Problem::residual(const Eigen::VectorXd& theta) const {
    if (theta.size() != grid.size)
        throw std::invalid_argument("Invalid solution vector size");

    Eigen::VectorXd F(grid.size);

    for (int i = 0; i + 1 < grid.Nr; ++i) {
        const double b = grid.b(i);

        for (int j = 1; j + 1 < grid.Nz; ++j) {
            const int k = grid.index(i, j);
            const double u = theta[k];

            double radial;
            if (not i) {
                const double ur = theta[grid.index(1, j)];
                radial = 4. * grid.ar * (ur - u);
            } else { // i > 0
                const double ul = theta[grid.index(i - 1, j)],
                             ur = theta[grid.index(i + 1, j)];
                radial = grid.ar * (ur - 2. * u + ul)
                       + b * (ur - ul);
            }

            const double ud = theta[grid.index(i, j - 1)],
                         uu = theta[grid.index(i, j + 1)];
            const double vertical = grid.az * (uu - 2. * u + ud);

            const double nonlinear = delta * std::exp(u);

            F[k] = radial + vertical + nonlinear;
        }
    }

    return F;
}

Eigen::SparseMatrix<double> Problem::jacobian(const Eigen::VectorXd& theta) const {
    if (theta.size() != grid.size)
        throw std::invalid_argument("Invalid solution vector size");

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(5 * grid.size);

    for (int i = 0; i + 1 < grid.Nr; ++i) {
        const double b = grid.b(i);

        for (int j = 1; j + 1 < grid.Nz; ++j) {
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
                triplets.emplace_back(
                    k,
                    grid.index(i + 1, j),
                    grid.ar + b
                );
            }

            triplets.emplace_back(
                k,
                grid.index(i, j - 1),
                grid.az
            );
            triplets.emplace_back(
                k,
                grid.index(i, j + 1),
                grid.az
            );

            const double u = theta[k];
            const double J_k_k = -2. * ((1. + i ? 0. : 1.) * grid.ar + grid.az)
                               + delta * std::exp(u);
            triplets.emplace_back(
                k,
                k,
                J_k_k
            );
        }
    }

    Eigen::SparseMatrix<double> J(grid.size, grid.size);
    J.setFromTriplets(triplets.begin(), triplets.end());

    return J;
}
