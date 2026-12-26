#pragma once
#include <vector>
template<typename I>
using Matrix = std::vector<std::vector<I> >;
using ull = unsigned long long;

namespace ecnt::algorithms {
    template<typename I>
    struct ExtendedGcdResult {
        I g;
        I u;
        I v;
    };


    template<typename I>
    ExtendedGcdResult<I> extended_gcd(I a, I b);

    template<typename I>
    I gcd(I a, I b);

    template<typename G>
    G power(G b, long long e);

    template<typename G>
    G modular_inverse(const G &a, const G &mod);

    template<typename F>
    F lift_scalar(long long n, const F &reference);

    template<typename G>
    G CRT(std::vector<G> values, std::vector<G> modules);

    std::vector<ull> prime_divisors(ull num);

    inline bool is_prime_small(long long n) {
        if (n < 2) return false;
        for (long long d{2}; d * d <= n; ++d) if (n % d == 0) return false;
        return true;
    }

    template<typename I>
    Matrix<I> mul_matrix(Matrix<I> &L, Matrix<I> &R);

    template<typename I>
    Matrix<I> strassen_square(Matrix<I> &L, Matrix<I> &R);

    template<typename I>
    Matrix<I> mul_blocked(Matrix<I> &L, Matrix<I> &R, size_t m);

    template<typename I>
    Matrix<I> pad_mat(Matrix<I> &mat, size_t N);

    template<typename I>
    Matrix<I> add_mat(Matrix<I> &L, Matrix<I> &R);

    template<typename I>
    Matrix<I> sub_mat(Matrix<I> &L, Matrix<I> &R);

    ull random_ull(ull l, ull r);

    template<typename G>
    ull find_order(const G &g, ull group_order);

    template<typename F>
    bool quadratic_residue(const F &a);

    template<typename F>
    bool quadratic_residue(const F &a, ull N);

    template<typename F>
    F tonelli_shanks(const F &a, ull N); // tonelli shanks for fields


    ull cornacchia(ull p, ull u);
}
