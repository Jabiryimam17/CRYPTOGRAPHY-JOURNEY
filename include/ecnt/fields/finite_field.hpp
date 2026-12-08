#pragma once

#include <ecnt/polynomials/polynomialmod.hpp>
using ull = unsigned long long;
namespace ecnt {

    template<typename F>
    PolynomialMod<F> rabin_irreducible_generator(size_t n, F r);

    template<typename F>
    PolynomialMod<F> ben_or_irreducible_generator(size_t n, F r);




    template<typename F>
    PolynomialMod<F> rand_gen_poly(size_t n, F r);
}