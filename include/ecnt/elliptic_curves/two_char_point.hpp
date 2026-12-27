#pragma once

#include <ecnt/elliptic_curves/general_point.hpp>
#include <ecnt/elliptic_curves/two_char_ec.hpp>

namespace ecnt::affine {
    template<typename F>
    class TPoint : public GPoint<F> {
    public:
        TPoint(F x, F y, TECGG<F>* E);

        explicit TPoint(TECGG<F>* E);

        explicit TPoint(const GPoint<F>& P);

        TECGG<F>* curve() const;

        TPoint operator*(long long s) const;

        friend TPoint operator*(long long s, const TPoint& P) {
            return P * s;
        }
    };

    template<typename F>
    class TZPoint : public GPoint<F> {
    public:
        TZPoint(F x, F y, TZECG<F>* E);

        explicit TZPoint(TZECG<F>* E);

        explicit TZPoint(const GPoint<F>& P);

        TZPoint operator*(long long s) const;

        TZPoint doublep() const;

        friend TZPoint operator*(long long s, const TZPoint& P) {
            return P * s;
        }
    };

    template<typename F>
    class TNPoint : public GPoint<F> {
    public:
        TNPoint(F x, F y, TNECG<F>* E);

        explicit TNPoint(TNECG<F>* E);

        explicit TNPoint(const GPoint<F>& P);

        TNPoint operator*(long long s) const;

        TNPoint doublep() const;

        friend TNPoint operator*(long long s, const TNPoint& P) {
            return P * s;
        }
    };
}
