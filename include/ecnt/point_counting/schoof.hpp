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
     ll find_class(const ECGS<F>& E, ll l, ll q);


    template<typename F>
    ll handle_two(const ECGS<F>& E, ll q);




    template<typename F>
    ll find_classw(const ECGS<F>& E, ll l, ll q,PolynomialMod<F>& EX, PolynomialMod<F>& XQ, PolynomialMod<F>& EXN, Polynomial<F>& psil);



    ll compose_class(const std::vector<ll> &classes, const std::vector<ll>& modules, ll q);

    template<typename F>
    bool coprime(const PolynomialMod<F>& a, Polynomial<F>& psil);
    template<typename F>
    std::pair<PolynomialMod<F>, PolynomialMod<F>> point_k(const ECGS<F>& E, const PolynomialMod<F>& EX, const Polynomial<F>& psil, ll k);
}
