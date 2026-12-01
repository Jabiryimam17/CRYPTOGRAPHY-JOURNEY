#pragma once

#include <stdexcept>
#include <ecnt/elliptic_curves/singular_curves.hpp>
#include <ecnt/polynomials/algorithms.hpp>

//TODO: shifting of curves
namespace ecnt::affine {
    template<typename F>
    TRP<F>::TRP(F x, F y):x(x), y(y) {
        if (y==y-y) throw std::invalid_argument("singular point");
        if (y*y!=x*x*x) throw std::invalid_argument("point not on the curve");
    }

    template<typename F>
    TRP<F>::TRP():infinity(true),x(F{0}), y(F{0}){};

    template<typename F>
    TRP<F> TRP<F>::operator+(const TRP& rhs) const {
        F l{infinity?(x-x):x/y};
        F r{rhs.infinity?(x-x):rhs.x/rhs.y};
        F res{l+r};
        if (res==x-x) return {};
        F rres{res.inverse()};
        return {(rres*rres), {rres*rres*rres}};
    }

    template<typename F>
    TRP<F> TRP<F>::operator-(const TRP& rhs) const {
        return (*this)+(-rhs);
    }
    template<typename F>
    TRP<F> TRP<F>::operator-() const {
        if (infinity) return (*this);
        F g{-(x/y)};
        F rg{g.inverse()};
        return {rg*rg, rg*rg*rg};
    }

    template<typename F>
    TRP<F> TRP<F>::operator*( long long s) {
        if (infinity) return {};
        F g{x/y};
        F r{s*g};
        if (r==r-r) return {};
        F rr{r.inverse()};
        return {rr*rr, rr*rr*rr};
    }


    template<typename F>
    DRP<F>::DRP(F x, F y, F ra):x(x), y(y), ra(ra) {
        if (ra==ra-ra) throw std::invalid_argument("triple root");
        if (y*y!=x*x*(x+ra*ra)) throw std::invalid_argument("point not on the curve");
    }

    template<typename F>
    DRP<F>::DRP(F ra):infinity(true),x(ra-ra), y(ra-ra),ra(ra) {
        if (ra==ra-ra) throw std::invalid_argument("triple root");
    }

    template<typename F>
    DRP<F> DRP<F>::operator+(const DRP& rhs) const {
        F res{iso()*rhs.iso()};
        return inverse_iso(res);
    }

    template<typename F>
    DRP<F> DRP<F>::operator-() const {
        return inverse_iso(iso().inverse());
    }
    template<typename F>
    DRP<F> DRP<F>::operator-(const DRP&rhs) const {
        return (*this)+(-rhs);
    }
    template<typename F>
    DRP<F> DRP<F>::operator*(long long s) const {
        return inverse_iso(iso()^s);
    }

    template<typename F>
    F DRP<F>::iso() const {
        F _0{ra-ra};
        F _1{algorithms::lift_scalar(1,_0)};
        F r{infinity?_1:(y+ra*x)/(y-ra*x)};
        return r;
    }
    template<typename F>
    DRP<F> DRP<F>::inverse_iso(F g) const {
        F _0{ra-ra};
        F _1{algorithms::lift_scalar(1,_0)};
        if (g==_1) return {};
        F _4{algorithms::lift_scalar(4, _0)};
        F rx{(_4*ra*ra*g)/((g-1)^2)};
        F ry{(_4*(ra^3)*g*(g+1))/((g-1)^3)};
        return {rx, ry, ra};
    }






}