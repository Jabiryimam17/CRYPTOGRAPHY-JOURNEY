#pragma once

#include <stdexcept>
#include<ecnt/transformations/weierstrass_interconversions.hpp>
#include <ecnt/polynomials/algorithms.hpp>

namespace ecnt::affine {
    template<typename F>
    ECGS<F> general_to_short_weistrass_curve(const ECGG<F>& EG) {
        if (EG.a.characterstic<=3) throw std::invalid_argument("Characteristic must be greater than 3");
        F _0{EG.a-EG.a};
        F _4{algorithms::lift_scalar(4, _0)};
        F _2{algorithms::lift_scalar(2, _0)};
        F _3{algorithms::lift_scalar(3, _0)};
        F _27{algorithms::lift_scalar(27, _0)};
        F ap{EG.b+EG.a*EG.a/_4};
        F bp{EG.d+EG.a*EG.c/_2};
        F cp{EG.c*EG.c/_4+EG.e};
        F A{bp-ap*ap/_3};
        F B{cp-ap*bp/_3+_2*(ap^3)/_27};
        return {A, B};

    };

    template<typename F>
    Point<F> general_to_short_weistrass_point(const ECGG<F>& EG, const ECGS<F>& ES, const GPoint<F>& point) {
        if (point.inf) return ES.point();
        auto [a, b, c, d, e] = EG.coefficients();
        (void) d;
        (void) e;
        const F _2{algorithms::lift_scalar(2, a)}, _3{algorithms::lift_scalar(3, a)}, _4{algorithms::lift_scalar(4, a)};
        const F ap{b + a * a / _4};
        return ES.point(point.x + ap / _3, point.y + (a * point.x + c) / _2);
    }

}