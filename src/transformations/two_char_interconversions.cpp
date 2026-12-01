#pragma once

#include<ecnt/transformations/two_char_interconversions.hpp>

namespace ecnt::affine {
    template<typename F>
    std::unique_ptr<ECGG<F> > reduce_two_curve(const TECGG<F> &E) const {
        auto [a,b,c,d,e]{E.ECGG};
        if (a == a - a) {
            F ap{c};
            F bp{b * b + d};
            F cp{b * d + e};
            return std::make_unique<TZECG<F> >(ap, bp, cp);
        }
        F ap{b / (a * a)};
        F bp{(e / (a ^ 6)) + (b * c * c / (a ^ 8)) + (d * c) / (a ^ 7) + ((c ^ 4) / (a ^ 10))};
        return std::make_unique<TNECG<F> >(ap, bp);
    };

    template<typename F>
    TNPoint<F> nreduce_two_point(const TPoint<F> &P) const {
        auto [a,b,c,d,e]{P->E::ECGG};
        auto EM{reduce_two_curve(P->E)};
        auto x{P.x}, y{P.y};
        F xr{(x - (c / a)) / (a * a)};
        F yr{(y - (a * a * d + c*c) / (a ^ 3))/ (a ^ 3)};
        return {xr, yr, EM};
    }

    template<typename F>
    TZPoint<F> zreduce_two_point(const TPoint<F> &P) const {
        auto EM{reduce_two_curve(P->E)};
        return {P.x - P->E::ECGG.b, P.y, EM};
    }

    template<typename F>
    TPoint<F> raise_two_point(const TNPoint<F> &P, const TECGG<F> &E) const {
        auto [a,b,c,d,e]{E.ECGG};
        auto x{P.x}, y{P.y};
        F xr{a * a * x + c / a}, yr{y * (a ^ 3) + ((a * a * d + c * c) / (a ^ 3))};
        return {xr, yr, E};
    }

    template<typename F>
    TPoint<F> raise_two_point(const TZPoint<F> &P, TECGG<F> &E) const {
        return {P.x+E::ECGG.b, P.y, E};
    }
}
