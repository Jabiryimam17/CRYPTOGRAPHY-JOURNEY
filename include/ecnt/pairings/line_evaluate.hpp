#pragma once

#include <ecnt/elliptic_curves/point.hpp>

namespace ecnt::affine {
    template<typename F>
    F line_evaluate(const Point<F>& P, const Point<F>& R, const Point<F>& Q);
}