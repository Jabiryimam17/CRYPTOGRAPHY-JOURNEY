#pragma once

#include <ecnt/polynomials/polynomialmod.hpp>
using ull = unsigned long long;

namespace ecnt {
    template<typename F>
    Polynomial<F> rabin_irreducible_generator(unsigned long long q, size_t n, F r);


    template<typename F>
    Polynomial<F> ben_or_irreducible_generator(unsigned long long q, size_t n, F r);


    template<typename F>
    Polynomial<F> rand_gen_poly(size_t n, F r);

    template<typename F>
    class FField:public PolynomialMod<F>{
        ull n;
        ull p,q;
        ull u;
        FField(ull n, ull p , ull q, ull u, PolynomialMod<F> M);

        FField(ull _u, const FField& r);
        FField lift_scalar(ull _u);

        FField rand();

        FField operator++() const;

        bool operator==(const FField& rhs);

        ull order_g() const;

        ull get_id() const;

    };

}
