#include <stdexcept>
#include <ecnt/transformations/quartic_to_weierstrass.hpp>
#include <ecnt/polynomials/algorithms.hpp>

namespace ecnt::affine {
    template<typename F>
    ECGG<F> quartic_to_weierstrass_curves(const QuarticCurve<F>& quartic_curve, const QPoint<F>& point) {
        F p = point.x, q = point.y;
        F _0{q-q};
        if (!quartic_curve.check_point(point)) throw std::invalid_argument("Point is not on the quartic curve");
        QuarticCurve<F> shifted_curve{quartic_curve.shift_curve(p)};
        auto [a, b, c, d, e]{shifted_curve};

        if (q == _0) {
            if (d == _0) throw std::invalid_argument("Singular Curve");

            return ECGG<F>{
                _0,
                c,
                _0,
                b*d,
                a*d*d
            };
        }
        F _2{algorithms::lift_scalar(2, q)};
        F _4{algorithms::lift_scalar(4, q)};
        F ap{d/q};
        F bp{c-(d*d/(_4*q*q))};
        F cp{_2*q*b};
        F dp{-(_4*q*q*a)};
        F ep{bp*dp};
        return {ap, bp, cp, dp, ep};

    }

    template<typename F>
    GPoint<F> quartic_to_weierstrass_points(const QuarticCurve<F>& quartic_curve, const QPoint<F>& point, const QPoint<F>& rpoint) {
        if (!quartic_curve.check_point(point)) throw std::invalid_argument("Point is not on the quartic curve");
        ECGG<F> E{quartic_to_weierstrass_curves(quartic_curve, rpoint)};
        auto [p, q]{rpoint};
        auto [u, v]{point};
        auto [a, b, c, d, e]{quartic_curve.shift_curve(p)};
        (void) a;
        (void) b;
        (void) e;
        u = u-p;
        if (u == q - q && v == q) return GPoint<F>{static_cast<ECGG<F>*>(nullptr)};
        if (q == q - q) return GPoint<F>{d/u, d*v/(u*u), static_cast<ECGG<F>*>(nullptr)};
        if (u == q - q) {
            auto [ea, eb, ec, ed, ee]{E.coefficients()};
            (void) ed;
            (void) ee;
            return GPoint<F>{
                -eb,
                ea*eb-ec,
                static_cast<ECGG<F>*>(nullptr)
            };
        }
        F _2{algorithms::lift_scalar(2, q)};
        F _4{algorithms::lift_scalar(4, q)};
        return GPoint<F>{
            (_2*q*(v+q)+d*u)/(u*u),
            (_4*q*q*(v+q)+_2*q*(d*u+c*u*u)-(d*d*u*u/(_2*q)))/(u*u*u),
            static_cast<ECGG<F>*>(nullptr)
        };
    }
}
