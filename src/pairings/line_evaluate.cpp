#pragma once


#include <ecnt/pairings/line_evaluate.hpp>
namespace ecnt::affine {
    template<typename F>
    F line_evaluate(const Point<F>& P, const Point<F>& R, const Point<F>& Q) {
        auto [xq, yq]{Q.get_coordinates()};
        auto [xp, yp]{P.get_coordinates()};
        auto [xr, yr]{R.get_coordinates()};

        if (P.infinity &&R.infinity) return xq(1);
        if (P.infinity) return xq-xr;
        if (R.infinity) return xq-xp;


        F m;
        if (xp==xr) {
            if (yp==yr || yp-yp==yp) return xq-xp;
            m=(xp(3)*xp*xp+P.E.A)/(xp(2)*xp);
        } else m=(yr-yp)/(xr-xp);
        return yq-yp-m*(xq-xp);
    }
}