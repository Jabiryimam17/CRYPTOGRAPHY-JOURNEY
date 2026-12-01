#pragma once

#include "ecnt/elliptic_curves/two_char_point.hpp"
#include "ecnt/elliptic_curves/ecgg.hpp"
#include "ecnt/polynomials/algorithms.hpp"
#include "ecnt/transformations/two_char_interconversions.hpp"
namespace ecnt::affine {
    template<typename F>
    TECGG<F>::TECGG(F a, F b, F c, F d, F e) :ECGG<F>(a, b, c, d, e) {
        ER=reduce_two_curve(*this);
    }

    template<typename F>
    TZECG<F>::TZECG(F a, F b, F c) :ECGG<F>(a-a, a-a, a-a, a, b, c) {
        if (a==a-a) throw std::invalid_argument("singular curve");
    }

    template<typename F>
    F TZECG<F>::j_invariant() const override {
        return a-a;
    }

    template<typename F>
    TNECG<F>::TNECG(F a, F b) :ECGG<F>(a-a, a, a-a, a-a, a-a, b) {
        if (b==a-a) throw std::invalid_argument("singular curve");
    }

    template<typename F>
    F TNECG<F>::j_invariant() const override {
        F _1{algorithms::lift_scalar(1, a)};
        return _1/b;
    }
}