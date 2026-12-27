#pragma once

#include <stdexcept>
#include <ecnt/elliptic_curves/two_char_ec.hpp>
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/transformations/two_char_interconversions.hpp>

namespace ecnt::affine {
    template<typename F>
    TZECG<F>::TZECG(F c, F d, F e) : ECGG<F>(c - c, c - c, c, d, e) {}

    template<typename F>
    F TZECG<F>::j_invariant() const {
        return this->c - this->c;
    }

    template<typename F>
    TNECG<F>::TNECG(F b, F e)
        : ECGG<F>(algorithms::lift_scalar(1, b), b, b - b, b - b, e) {}

    template<typename F>
    F TNECG<F>::j_invariant() const {
        return algorithms::lift_scalar(1, this->e) / this->e;
    }

    template<typename F>
    TECGG<F>::TECGG(F a, F b, F c, F d, F e) : ECGG<F>(a, b, c, d, e) {
        if (!(algorithms::lift_scalar(2, a) == a - a))
            throw std::invalid_argument("TECGG needs characteristic 2");
        ER = reduce_two_curve(*this);
    }

    template<typename F>
    bool TECGG<F>::ordinary() const {
        return !(this->a == this->a - this->a);
    }

    template<typename F>
    ECGG<F>* TECGG<F>::reduced() const {
        return ER.get();
    }
}
