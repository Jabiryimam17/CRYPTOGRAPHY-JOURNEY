#pragma once
#include <ecnt/polynomials/polynomial.hpp>
#include <ecnt/elliptic_curves/ecgs.hpp>
using ll =  long long;
namespace ecnt::affine {

    template<typename F>
    Polynomial<F> PSI(ll n, const Polynomial<F>& E);

    template<typename F>
    Polynomial<F> base_PSI(ll n, const Polynomial<F>& E);
    template<typename F>
    Polynomial<F> psi_even(ll n, const Polynomial<F>& E);

    template<typename F>
    Polynomial<F> psi_odd(ll n, const Polynomial<F>& E);



    template<typename F>
    Polynomial<F> PHI(ll n, const Polynomial<F>& E);




    template<typename F>
    Polynomial<F> OMEGA(ll n, const Polynomial<F>& E);


    template<typename F>
    Point<F> double_point(ll n, Point<F>& P);

    template<typename F>
    std::pair<Polynomial<F>, Polynomial<F>> double_formx(ll n, const ECGS<F>& E);


    template<typename F>
    bool check_ntorsion(ll n, Point<F>& P);

    template<typename F>
    std::pair<Polynomial<F>, Polynomial<F>> double_formy(ll n, const ECGS<F>& E);
}