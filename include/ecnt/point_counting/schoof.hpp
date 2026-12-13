#pragma once
#include <vector>

using ull = unsigned long long;
using ll = long long;
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/elliptic_curves/ecgs.hpp>
#include <ecnt/elliptic_curves/point.hpp>
#include <ecnt/torsion/division_polynomials.hpp>
#include <ecnt/polynomials/polynomialmod.hpp>
#include <ecnt/polynomials/polynomial.hpp>

namespace ecnt::affine {
    std::vector<ll> schoof_primes(double lnM, long long p);


    template<typename F>
    ll schoof_order_finder(const ECGS<F> &E);

    template<typename F>
    ll find_class(const ECGS<F>& E, ll l, ll q, PolynomialMod<F>& XL, PolynomialMod<F>& YL,Polynomial<F>& psil);


    template<typename F>
    bool check_equalf(const PolynomialMod<F> &left, ll j, ll q, const ECGS<F> &E);

    template<typename F>
    ll find_signf(const ECGS<F>& E, PolynomialMod<F>& YP, ll j);


    template<typename F>
    PolynomialMod<F> calc_leftx(const ECGS<F> &E, ll l, ll q);

    template<typename F>
    PolynomialMod<F> calc_lefty(const ECGS<F> &E, PolynomialMod<F> &XP, ll q, ll l);

    template<typename F>
    PolynomialMod<F> calc_righty(const ECGS<F>& E, ll j);

    template<typename F>
    ll find_classw(const ECGS<F>& E, ll l, ll q);

    template<typename F>
    bool check_exists(const ECGS<F>& E, ll w, ll l, ll q);

    template<typename F>
    ll find_signw(const ECGS<F>& E, ll w, ll l, ll q);

    ll compose_class(std::vector<ll> &classes, std::vector<ll>& modules, ll q);
}
