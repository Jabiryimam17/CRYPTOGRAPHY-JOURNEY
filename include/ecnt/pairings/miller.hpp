#pragma once


#include <ecnt/pairings/line_evaluate.hpp>
#include <ecnt/elliptic_curves/point.hpp>
using ull=unsigned long long;
namespace ecnt::affine {

    template<typename F>
    F calc_miller(ull n, Point<F>& P, Point<F>& R, Point<F>& QA, Point<F>& QB);

    template<typename F>
    F combine( F& jq, F& kq, Point<F>& PK, Point<F>& PJ, Point<F>& PJK, Point<F>& QA, Point<F>& QB);
}