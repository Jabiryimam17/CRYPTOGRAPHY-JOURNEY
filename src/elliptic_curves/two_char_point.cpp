#pragma once

#include <cstdlib>
#include <ecnt/elliptic_curves/two_char_point.hpp>
#include <ecnt/elliptic_curves/general_point.hpp>
#include <ecnt/transformations/two_char_interconversions.hpp>

//TODO: projective version
namespace ecnt::affine {
    template<typename F>
    TPoint<F>::TPoint(F x, F y, TECGG<F>* E) : GPoint<F>(x, y, E) {}

    template<typename F>
    TPoint<F>::TPoint(TECGG<F>* E) : GPoint<F>(E) {}

    template<typename F>
    TPoint<F>::TPoint(const GPoint<F>& P) : GPoint<F>(P) {}

    template<typename F>
    TECGG<F>* TPoint<F>::curve() const {
        return static_cast<TECGG<F>*>(this->E);
    }

    template<typename F>
    TPoint<F> TPoint<F>::operator*(long long s) const {
        TECGG<F>& E{*curve()};
        if (E.ordinary()) return raise_two_point(nreduce_two_point(*this) * s, E);
        return raise_two_point(zreduce_two_point(*this) * s, E);
    }

    template<typename F>
    TZPoint<F>::TZPoint(F x, F y, TZECG<F>* E) : GPoint<F>(x, y, E) {}

    template<typename F>
    TZPoint<F>::TZPoint(TZECG<F>* E) : GPoint<F>(E) {}

    template<typename F>
    TZPoint<F>::TZPoint(const GPoint<F>& P) : GPoint<F>(P) {}

    template<typename F>
    TZPoint<F> TZPoint<F>::operator*(long long s) const {
        TZPoint R{static_cast<TZECG<F>*>(this->E)};
        TZPoint B{*this};
        if (s < 0) B = TZPoint{-B};
        s = std::llabs(s);
        while (s) {
            if (s & 1) R = TZPoint{R + B};
            s >>= 1;
            if (s) B = B.doublep();
        }
        return R;
    }

    template<typename F>
    TZPoint<F> TZPoint<F>::doublep() const {
        if (this->inf) return *this;
        auto* curve = static_cast<TZECG<F>*>(this->E);
        auto [a, b, c, d, e]{curve->coefficients()};
        (void) a;
        (void) b;
        (void) e;
        const F x{this->x}, y{this->y};
        const F m{(x * x + d) / c};
        const F xr{m * m};
        const F yr{c + m * (xr + x) + y};
        return {xr, yr, curve};
    }

    template<typename F>
    TNPoint<F>::TNPoint(F x, F y, TNECG<F>* E) : GPoint<F>(x, y, E) {}

    template<typename F>
    TNPoint<F>::TNPoint(TNECG<F>* E) : GPoint<F>(E) {}

    template<typename F>
    TNPoint<F>::TNPoint(const GPoint<F>& P) : GPoint<F>(P) {}

    template<typename F>
    TNPoint<F> TNPoint<F>::operator*(long long s) const {
        TNPoint R{static_cast<TNECG<F>*>(this->E)};
        TNPoint B{*this};
        if (s < 0) B = TNPoint{-B};
        s = std::llabs(s);
        while (s) {
            if (s & 1) R = TNPoint{R + B};
            s >>= 1;
            if (s) B = B.doublep();
        }
        return R;
    }

    template<typename F>
    TNPoint<F> TNPoint<F>::doublep() const {
        if (this->inf) return *this;
        auto* curve = static_cast<TNECG<F>*>(this->E);
        auto [a, b, c, d, e]{curve->coefficients()};
        (void) a;
        (void) b;
        (void) c;
        (void) d;
        const F x{this->x}, y{this->y};
        if (x == x - x) return TNPoint<F>{curve};
        const F m{(y + x * x) / x};
        const F xr{((x ^ 4) + e) / (x * x)};
        const F yr{xr + m * (xr + x) + y};
        return {xr, yr, curve};
    }
}
