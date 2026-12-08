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
}