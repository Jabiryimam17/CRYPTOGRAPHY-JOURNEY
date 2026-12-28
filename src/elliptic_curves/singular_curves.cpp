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
        if (infinity) return rhs;
        if (rhs.infinity) return *this;
        F l{x/y};
        F r{rhs.x/rhs.y};
        F res{l+r};
        if (res==x-x) return {};
        F rres{res.inverse()};
        return {rres*rres, rres*rres*rres};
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
    TRP<F> TRP<F>::operator*(long long s) const {
        if (infinity) return {};
        F g{x/y};
        F r{algorithms::lift_scalar(s, g)*g};
        if (r==r-r) return {};
        F rr{r.inverse()};
        return {rr*rr, rr*rr*rr};
    }


    template<typename F>
    DRP<F>::DRP(F x, F y, F ra):x(x), y(y), ra(ra) {
        if (ra+ra==ra-ra) throw std::invalid_argument("need r != 0 and characteristic != 2");
        if (x==x-x && y==y-y) throw std::invalid_argument("singular point");
        if (y*y!=x*x*(x+ra*ra)) throw std::invalid_argument("point not on the curve");
    }

    template<typename F>
    DRP<F>::DRP(F ra):infinity(true),x(ra-ra), y(ra-ra),ra(ra) {
        if (ra+ra==ra-ra) throw std::invalid_argument("need r != 0 and characteristic != 2");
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
        if (g==_1) return DRP{ra};
        F _4{algorithms::lift_scalar(4, _0)};
        F rx{(_4*ra*ra*g)/((g-_1)^2)};
        F ry{(_4*(ra^3)*g*(g+_1))/((g-_1)^3)};
        return {rx, ry, ra};
    }






}