// author: Danila "akshin_" Axyonov

#pragma once

#include <cmath>
#include <stdexcept>

class Grid {
private:
    static double checked(double value, const char* const context) {
        if (not std::isfinite(value) or value <= 0.)
            throw std::invalid_argument(context);
        return value;
    }

    static int checked(int value, const char* const context) {
        if (value < 2)
            throw std::invalid_argument(context);
        return value;
    }

public:
    const double R;
    const int Nr;
    const double dr;
    const double dr2; // dr ^ 2

    const double H;
    const int Nz;
    const double dz;
    const double dz2; // dz ^ 2

    const double gamma;

    const double ar;
    const double az;

    const int num_unknowns;

    Grid(double R, double H, int Nr, int Nz) :
        R(checked(R, "Invalid R parameter")),
        Nr(checked(Nr, "Invalid Nr parameter")),
        dr(R / Nr),
        dr2(dr * dr),
        H(checked(H, "Invalid H parameter")),
        Nz(checked(Nz, "Invalid Nz parameter")),
        dz(2. * H / Nz),
        dz2(dz * dz),
        gamma(R / (2. * H)),
        ar(1. / dr2),
        az(4. * gamma * gamma / dz2),
        num_unknowns(Nr * (Nz - 1)) {}

    double b(int i) const {
        if (i <= 0 or Nr <= i)
            throw std::out_of_range("Invalid radial grid index");
        const double r = i * dr;
        return .5 / (r * dr);
    }

    // the linear index corresponding to grid node (i, j)
    int index(int i, int j) const {
        if (i < 0 or Nr <= i)
            throw std::out_of_range("Invalid radial grid index");
        if (j <= 0 or Nz <= j)
            throw std::out_of_range("Invalid axial grid index");
        return i * (Nz - 1) + j - 1;
    }
};
