#pragma once

#include <ecnt/elliptic_curves/point.hpp>
#include <ecnt/polynomials/polynomial.hpp>
namespace ecnt::affine {
    template<typename F>
    class ECGS {
        F A, B;
        friend class Point<F>;
    public:
        ECGS(F A, F B);

        Point<F> point(F x, F y) const;

        Point<F> point() const;


        std::pair<bool, Point<F>> point(F x) const;

        Point<F> randp() const;

        F j_invariant() const;

        bool isomorphic(const ECGS& rhs) const;

        F determinant() const;



        Polynomial<F> polyform() const;
        bool operator==(const ECGS& rhs) const;
    };
}
