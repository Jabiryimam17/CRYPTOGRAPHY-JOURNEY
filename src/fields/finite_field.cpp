#pragma once

#include "ecnt/fields/finite_field.hpp"

#include <cmath>

#include "ecnt/polynomials/algorithms.hpp"
namespace ecnt {

    template<typename F>
    Polynomial<F> rabin_irreducible_generator(unsigned long long q, size_t n, F r) {
        F _1{algorithms::lift_scalar(1, r)};

        F __1{algorithms::lift_scalar(-1, r)};
        auto prime_divisors{algorithms::prime_divisors(n)};
        while (true) {
            auto f{rand_gen_poly(n, r)};
            PolynomialMod<F> X{{r-r, _1}, f};
            PolynomialMod<F> H{X^q, f};
            auto a{H.fast_composition(n)};
            if (a!=X) continue;
            bool irredubile{true};
            for (auto& p:prime_divisors) {
                irredubile&=algorithms::gcd(f, (H.fast_composition(n/p)-X).value).degree()==0;
            }
            if (irredubile) return f;
        }
        return Polynomial<F>{};

    };

    template<typename F>
    Polynomial<F> ben_or_irreducible_generator(unsigned long long q, size_t n, F r) {
        F _1{algorithms::lift_scalar(1, r)};
        F __1{algorithms::lift_scalar(-1, r)};
        while (true) {
            auto f{rand_gen_poly(n, r)};
            PolynomialMod<F> H{{r-r, _1}, f};
            PolynomialMod<F> X{H, f};
            bool irreducible{true};
            for (size_t i{0}; i <= n/2&&irreducible; i++) {
                auto G{algorithms::gcd(f, (H-X).value)};
                irreducible &= G.degree()==0;
                H=H*X;
            }
            if (irreducible) return f;
        }
        return Polynomial<F>{};

    };

    template<typename F>
    Polynomial<F> rand_gen_poly(size_t n, F r) {
        Polynomial<F> R(n);
        for (size_t i{0}; i < n; i++) R[i]=r.rand();
        R[n]=algorithms::lift_scalar(1, r);
        return R;
    }

    template<typename F>
    FField<F>::FField(ull n, ull q, ull p, ull u, PolynomialMod<F> P):PolynomialMod<F>(P), n(n), p(p), q(q), u(u){};

    template<typename F>
    FField<F> FField<F>::rand() {
        ull f{algorithms::random_ull(1, std::pow(q, n)-1)};
        return lift_scalar(f);
    };

    template<typename F>
    FField<F>::FField(ull _u, const FField<F>& r):PolynomialMod<F>(r.lift_scalar(_u), r.modulus), n(r.n), p(r.p), q(r.q), u(_u) {

    };

    template<typename F>
    FField<F> FField<F>::lift_scalar(ull _u) {
        Polynomial<F> R(PolynomialMod<F>::values);
        ull cu{u};
        for (int i{0}; i < n; i++) {
            if (cu%q!=u%q) R[i]=(*this)[i].lift_scalar(_u%q);
            _u/=q,cu/=q;
        }
        if (u==0) return {n, q, p, _u, {R, PolynomialMod<F>::modulus}};

        auto d{PolynomialMod<F>::degree()};
        _u/=R[d]._u;
        R=R/R[d];
        return {n, q, p, _u, {R, PolynomialMod<F>::modulus}};
    }

    template<typename F>
    FField<F> FField<F>::operator++() const {
        ull order{order_g()};
        return lift_scalar((u+1)%order);
    }
    template<typename F>
    bool FField<F>::operator==(const FField& rhs) {
        return u==rhs.u;
    };

    template<typename F>
    ull FField<F>::order_g() const {
        return static_cast<ull>(pow(q, n));
    }

    template<typename F>
    ull FField<F>::get_id() const {
        return u;
    }

};
