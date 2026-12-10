#pragma once


#include <cstdint>
#include <ecnt/elliptic_curves/ecgs.hpp>
#include <ecnt/elliptic_curves/point.hpp>
using ull=unsigned long long;
using ll=long long;

namespace ecnt::affine {

    template<typename F>
    ull legendre_cnt(const ECGS<F>& E);


    template<typename F>
    ull baby_giant_step(Point<F>& P);

    template<typename F>
    ull find_egroup_order( const ECGS<F>& E);

    template<typename F>
    ull find_trace(ECGS<F>& E);

    template<typename F>
    ull find_egroup_order(ull a, ull q);

    template<typename F>
    ull find_trace(ull alpha, ull beta,  ull n);


    //y^2=x^3-kx where q=p i.e n=1 && k!=0 mod p
    template<typename F>
    ull find_order(const ECGS<F>& E);

}
