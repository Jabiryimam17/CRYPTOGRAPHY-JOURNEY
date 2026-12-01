#pragma once

#include <ecnt/elliptic_curves/two_char_point.hpp>
#include <ecnt/elliptic_curves/general_point.hpp>

#include "ecnt/transformations/two_char_interconversions.hpp"

//TODO: projective version
namespace ecnt::affine {
    template<typename F>
    TPoint<F>::TPoint(F x, F y, TECGG<F> *E) : GPoint<F>(x, y, E->ECGG), x(x), y(y), E(E) {
    };

    template<typename F>
    TPoint<F>::TPoint(TECGG<F> *E) : GPoint<F>(E->ECGG), E(E) {
    }

    template<typename F>
    TPoint<F> TPoint<F>::operator*(long long e) const override {
        if (GPoint<F>::infinity) return *this;
        TPoint<F> B{*this};
        if (e<0) B = B.inverse();
        e = std::llabs(e);
        if (GPoint<F>::E.a == x-x) {
            TZPoint<F> PZ{zreduce_two_point(B)};
            TZPoint<F> MP{e*PZ};
            return raise_two_point(MP, E);
        }
        TNPoint<F> PN{nreduce_two_point(B)};
        TNPoint<F> MP{e*PN};
        return raise_two_point(MP, E);
    }

    template<typename F>
    TZPoint<F>::TZPoint(F x, F y, TZECG<F> *E) : GPoint<F>(x, y, E->ECGG), x(x), y(y), E(E) {
    }

    template<typename F>
    TZPoint<F>::TZPoint(TZECG<F> *E) : GPoint<F>(E->ECGG), E(E) {
    }

    template<typename F>
    TZPoint<F> TZPoint<F>::operator*(long long e) const override {
        TZPoint R{E}, B{*this};
        if (e < 0) B = B.inverse();
        e = std::llabs(e);
        while (e) {
            if (e & 1) R = B + R;
            B = B.doublep();
            e >>= 1;
        }
        return R;
    }

    template<typename F>
    TZPoint<F> TZPoint<F>::doublep() const {
        if (GPoint<F>::infinity) return *this;
        F m{(x * x + E->b) / E->a};
        F xr{m * m}, yr{E->a + xr};
        return {xr, yr, E};
    }

    template<typename F>
    TNPoint<F>::TNPoint(F x, F y, TNECG<F> *E) : GPoint<F>(x, y, E->ECGG), E(E) {
    }

    template<typename F>
    TNPoint<F>::TNPoint(TNECG<F> *E) : GPoint<F>(E->ECGG), E(E) {
    }

    template<typename F>
    TNPoint<F> TNPoint<F>::operator*(long long e) const override {
        TNPoint R{E}, B{*this};
        if (e < 0) B = B.inverse();
        e = std::llabs(e);
        while (e) {
            if (e & 1) R = B + R;
            B = B.doublep();
            e >>= 1;
        }
        return R;
    }

    template<typename F>
    TNPoint<F> TNPoint<F>::doublep() const {
        if (GPoint<F>::infinity) return *this;
        F m{(y+x*x)/x};
        F xr{((x^4)+E->b)/(x*x)};
        F yr{(xr+m*(xr+x)+y)};
        return {xr, yr, E};
    }
}


