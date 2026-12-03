// author: Danila "akshin_" Axyonov

#pragma once

struct Grid {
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

    const int size;

    Grid(double R, double H, int Nr, int Nz) : R(R),
                                               Nr(Nr),
                                               dr(R / Nr),
                                               dr2(dr * dr),
                                               H(H),
                                               Nz(Nz),
                                               dz(2. * H / Nz),
                                               dz2(dz * dz),
                                               gamma(R / (2. * H)),
                                               ar(1. / dr2),
                                               az(4. * gamma * gamma / dz2),
                                               size(Nr * Nz) {}

    double b(int i) const {
        const double r = i * dr;
        return .5 / (r * dr);;
    }

    // an index after linearizing by the index in the original grid
    int index(int i, int j) const {
        return i * (Nz - 1) + j - 1;
    }
};
