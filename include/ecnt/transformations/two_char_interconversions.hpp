#pragma once

#include <memory>
#include <ecnt/elliptic_curves/two_char_ec.hpp>
#include <ecnt/elliptic_curves/two_char_point.hpp>

namespace ecnt::affine {
    template<typename F>
    std::shared_ptr<ECGG<F>> reduce_two_curve(const TECGG<F>& E);

    template<typename F>
    TNPoint<F> nreduce_two_point(const TPoint<F>& P);

    template<typename F>
    TZPoint<F> zreduce_two_point(const TPoint<F>& P);

    template<typename F>
    TPoint<F> raise_two_point(const TNPoint<F>& P, const TECGG<F>& E);

    template<typename F>
    TPoint<F> raise_two_point(const TZPoint<F>& P, const TECGG<F>& E);
}
