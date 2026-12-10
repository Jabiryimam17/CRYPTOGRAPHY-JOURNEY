
#pragma once


#include <cassert>
#include <cmath>
#include <map>
#include <numeric>
#include <ecnt/point_counting/point_counts.hpp>

#include "ecnt/fields/prime_field.hpp"
#include "ecnt/polynomials/polynomial.hpp"
#include "ecnt/polynomials/algorithms.hpp"
namespace ecnt::affine {

    template<typename F>
    ull legendre_cnt(const ECGS<F>& E) {
        ull orderm{static_cast<ull>(pow(E.A.q, E.A.n)-1)};
        Polynomial<F> EP({F{1}, F{0}, E.A, E.B});
        ull cnt{0};
        for (F f{1}; f.u != 0; ++f) {
            F fp{EP.eval(f)};
            auto R{fp^(orderm/4)};
            if (R==F{1}) cnt++;
            else if (R!=F{0}) cnt--;
        }
        return cnt;

    };

    template<typename F>
    ull baby_giant_step(Point<F>& P) {
        ull q{P.x.order_g()};
        std::map<ull, std::pair<ll, ull>> prepoints;
        ll m{static_cast<ll>(pow(q, 0.25))+1};
        Point<F> Q{(q+1)*P}, PP{P.E}, PL{Q-2*m*m*P};
        for (ll i{0}; i<m; ++i) {
            auto [x,y]{PP.get_id()};
            prepoints[x] = {i, y};
            PP += P;
        }
        for (ll k{-m}; k <= m; ++k) {
            auto [x,y]{PL.get_id()};
            if (prepoints.count(x)) {
                auto [j,ys]{prepoints[x]};
                return algorithms::find_order(P, q+1+2*m*k+(y==ys?j:-j));
            }
            PL += P;
        }
        return 0;

    };

    template<typename F>
    ull find_egroup_order(const ECGS<F>& E) {
        F a{E.A};
        ull q{a.order_g()};
        ull bound{static_cast<ull>(4*pow(q, 0.5))+1};
        ull cand{1};
        while (cand < bound) {
            F x{a.rand()};
            Point<F> PG{E(x)};
            ull ordf{baby_giant_step(PG)};
            cand=cand*ordf/std::gcd(ordf, cand);
        }
        ull right{q+1+2*static_cast<ull>(pow(q, 0.5))};
        return right/cand*cand;
    };
    template<typename F>
    ull find_egroup_order(ull a, ull q) {
        return q+1-a;
    }
    template<typename F>
    ull find_trace(ECGS<F>& E) {
        return E.A.order_g()+1-find_egroup_order(E);
    }

    template<typename F>
    ull find_trace(ull alpha, ull beta,  ull n) {
        return pow(alpha, n)+pow(beta, n);
    }

    //TODO: find sn using matrix form
    // template<typename F>
    // ull find_rec_trace(ull a, ull q);


    //y^2=x^3-kx where q=p i.e n=1 && k!=0 mod p, k is qudratic residue
    // need reviewing
    template<typename F>
    ull find_order(ull k, ull p) {
        assert(p%2==1);
        assert(algorithms::quadratic_residue(k));
        if (p%4==3) return p+1;
        F u{algorithms::tonelli_shanks(fields::PrimeField(p-1,p))};
        u=std::min(u, p-u);
        F a{algorithms::cornacchia(p, k)};
        F b{static_cast<ull>(sqrt(p-a*a))};
        if (b%2) swap(a, b);
        if ((a+b)%4!=3) a=p-a;
        if (algorithms::quadratic_residue(algorithms::tonelli_shanks(k))) return p+1-2*a;
        return p+1+2*a;
    };



}
