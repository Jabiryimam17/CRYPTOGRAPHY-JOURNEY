#pragma once

#include <stdexcept>
#include <ecnt/transformations/two_char_interconversions.hpp>

namespace ecnt::affine {
    template<typename F>
    std::shared_ptr<ECGG<F>> reduce_two_curve(const TECGG<F>& E) {
        auto [a, b, c, d, e]{E.coefficients()};
        if (!E.ordinary())
            return std::make_shared<TZECG<F>>(c, b * b + d, b * d + e);

        const F r{c / a}, t{(a * a * d + c * c) / (a ^ 3)};
        const F bp{(b + r) / (a * a)};
        const F ep{(e + r * d + r * r * b + (r ^ 3) + t * t) / (a ^ 6)};
        return std::make_shared<TNECG<F>>(bp, ep);
    }

    template<typename F>
    TNPoint<F> nreduce_two_point(const TPoint<F>& P) {
        const TECGG<F>& E{*P.curve()};
        if (!E.ordinary()) throw std::logic_error("curve has a = 0: use zreduce_two_point");
        auto* R = static_cast<TNECG<F>*>(E.reduced());
        if (P.is_infinity()) return TNPoint<F>{R};
        auto [a, b, c, d, e]{E.coefficients()};
        (void) b;
        (void) e;
        const F t{(a * a * d + c * c) / (a ^ 3)};
        return TNPoint<F>{R->point((P.x_coordinate() - c / a) / (a * a), (P.y_coordinate() - t) / (a ^ 3))};
    }

    template<typename F>
    TZPoint<F> zreduce_two_point(const TPoint<F>& P) {
        const TECGG<F>& E{*P.curve()};
        if (E.ordinary()) throw std::logic_error("curve has a != 0: use nreduce_two_point");
        auto* R = static_cast<TZECG<F>*>(E.reduced());
        if (P.is_infinity()) return TZPoint<F>{R};
        auto [a, b, c, d, e]{E.coefficients()};
        (void) a;
        (void) c;
        (void) d;
        (void) e;
        return TZPoint<F>{R->point(P.x_coordinate() + b, P.y_coordinate())};
    }

    template<typename F>
    TPoint<F> raise_two_point(const TNPoint<F>& P, const TECGG<F>& E) {
        if (P.is_infinity()) return TPoint<F>{E.point()};
        auto [a, b, c, d, e]{E.coefficients()};
        (void) b;
        (void) e;
        const F t{(a * a * d + c * c) / (a ^ 3)};
        return TPoint<F>{E.point(a * a * P.x_coordinate() + c / a, (a ^ 3) * P.y_coordinate() + t)};
    }

    template<typename F>
    TPoint<F> raise_two_point(const TZPoint<F>& P, const TECGG<F>& E) {
        if (P.is_infinity()) return TPoint<F>{E.point()};
        auto [a, b, c, d, e]{E.coefficients()};
        (void) a;
        (void) c;
        (void) d;
        (void) e;
        return TPoint<F>{E.point(P.x_coordinate() + b, P.y_coordinate())};
    }
}
