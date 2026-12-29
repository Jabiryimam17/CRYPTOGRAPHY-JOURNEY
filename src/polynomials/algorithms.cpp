#include <cassert>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <cstdlib>
#include <random>
#include <type_traits>
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/polynomials/polynomial.hpp>
#include <ecnt/polynomials/polynomialmod.hpp>
#include <ecnt/fields/prime_field.hpp>
std::mt19937_64 rng(std::chrono::steady_clock::now().time_since_epoch().count());

namespace ecnt::algorithms {
    namespace detail {
        template<typename T>
        struct RingTraits {
            static T zero(const T &ref) { return ref - ref; }
            static T one(const T &ref) { return lift_scalar(1, ref); }
        };

        template<typename F>
        struct RingTraits<ecnt::Polynomial<F>> {
            static ecnt::Polynomial<F> zero(const ecnt::Polynomial<F> &ref) {
                const F c = ref.coefficients.empty() ? F{0} : ref.coefficients[0];
                return ecnt::Polynomial<F>(c - c);
            }
            static ecnt::Polynomial<F> one(const ecnt::Polynomial<F> &ref) {
                const F c = ref.coefficients.empty() ? F{0} : ref.coefficients[0];
                return ecnt::Polynomial<F>(lift_scalar(1, c));
            }
        };
    }

    template<typename I>
    ExtendedGcdResult<I> extended_gcd(I a, I b) {
        const I zero{detail::RingTraits<I>::zero(a)};
        const I one{detail::RingTraits<I>::one(a)};
        I up{zero}, upp{one};
        I vp{one}, vpp{zero};
        while (b != zero) {
            I q{a / b}, r{a % b};
            I un{upp - q * up}, vn{vpp - q * vp};
            a = b;
            b = r;
            upp = up, vpp = vp;
            up = un, vp = vn;
        }
        return {a, upp, vpp};
    }

    template<typename I>
    I gcd(I a, I b) {
        while (b != I{0}) {
            I q{a / b}, r{a % b};
            a = b;
            b = r;
        }
        return a;
    }


    template<typename G>
    G power(G b, long long e) {
        if (e < 0) {
            throw std::domain_error("Negative exponent is not supported for this type");
            e = -e;
        }

        G r{detail::RingTraits<G>::one(b)};

        while (e) {
            if (e & 1) r = r * b;
            b = b * b;
            e >>= 1;
        }

        return r;
    }

    template<typename G>
    G modular_inverse(const G &a, const G &mod) {
        auto result{extended_gcd(a, mod)};

        if (result.g != G{1})
            throw std::domain_error("Inverse not found");

        return result.u % mod;
    }

    template<typename G>
    G CRT(std::vector<G> values, std::vector<G> modules) {
        if (values.size() != modules.size()) throw std::invalid_argument("Size mismatch");
        size_t n{values.size()};
        G M{1};
        for (auto& m:modules) {
            auto g{gcd(M, m)};
            if (g!=G{1}) throw std::domain_error("Not Pairwise Prime");
            M=M*m;
        }

        G x{0};

        for (size_t i = 0; i < n; i++) {
            G Mi {M / modules[i]};

            G inv { modular_inverse(Mi, modules[i])};

            x = x + values[i] * Mi * inv;
        }
        return x;
    }

    template<typename F>
    F lift_scalar(long long n, const F &reference) {
        const bool is_negative = n < 0;
        unsigned long long k = static_cast<unsigned long long>(std::llabs(n));

        const F zero = reference - reference;
        F one = zero;

        if constexpr (std::is_same_v<F, ecnt::fields::PrimeField>) {
            one = ecnt::fields::PrimeField(1, reference.characterstic);
        } else {
            one = zero + F{1};
        }

        F result = zero;
        F base = one;

        while (k) {
            if (k & 1ULL) result = result + base;
            base = base + base;
            k >>= 1ULL;
        }

        return is_negative ? -result : result;
    }

    std::vector<ull> prime_divisors(ull num) {
        ull m= std::sqrt(num)+1;
        std::vector<ull> res;
        for (ull p{2}; p <= m; p++) {
            if (num%p==0) res.push_back(p);
            while (num%p==0) num/=p;
        }
        if (num!=1) res.push_back(num);
        return res;
    }

    bool is_prime_small(long long n);


    ull random_ull(ull l, ull r) {
        return std::uniform_int_distribution<ull>(l, r)(rng);
    }

    template<typename G>
    ull find_order(const G& g, ull group_order) {
        ull candidate{group_order};
        for (ull p{2}; p*p < candidate; p++) {
            bool in{true};
            while (group_order%p==0) {
                if (in&&g.pow(candidate/p)==G{1}) candidate/=p;
                else in=false;
                group_order/=p;
            }
        }
        return candidate;
    };

    template<typename F>
    bool quadratic_residue(const F& a) {
        return a.pow(a.order_g()-1)/2==F{1};
    }

    template<typename F>
    bool quadratic_residue(const F& a, ull N) {
        return a.pow(N-1)/2==F{1};
    }
    template<typename F>
    F tonelli_shanks(const F& a, ull N) {
        if (a==F{0}) return F{0};
        ull q{N}, m{0};
        while (q%2==0) q/=2, m++;
        if (m==0) return a.pow(N/2-1);

        assert(quadratic_residue(a));

        F z{a.rand()};
        while (quadratic_residue(z)) z=a.rand();

        F c{z.pow(q)};
        F x{a.pow((q+1)/2)}, t{a.pow(q)};
        while (t!=F{1}) {
            ull ord{find_order(t, m)};
            ull i{0};
            while (ord>1) ord/=2, i++;
            F b{c.pow(1ull<<(m-i-1))};
            x=x*b;
            t=t*b*b;
            c=b*b;
            m=i;
        }

        return x;
    };
    ull cornacchia(ull p, ull u) {
        ull ra{p}, rb{u};
        while (ra*ra>p) {
            ull t{rb};
            rb=ra%rb;
            ra=t;
        }
        return rb;
    };

    template ExtendedGcdResult<int> extended_gcd<int>(int a, int b);
    template int gcd<int>(int a, int b);
    template unsigned long long gcd<unsigned long long>(unsigned long long a, unsigned long long b);
    template int power<int>(int b, long long e);
    template int modular_inverse<int>(const int &a, const int &mod);
    template int CRT<int>(std::vector<int> values, std::vector<int> modules);

    template ExtendedGcdResult<ecnt::Polynomial<int>> extended_gcd<ecnt::Polynomial<int>>(ecnt::Polynomial<int> a,
                                                                                             ecnt::Polynomial<int> b);
    template ecnt::Polynomial<int> power<ecnt::Polynomial<int>>(ecnt::Polynomial<int> b, long long e);

    template ExtendedGcdResult<ecnt::Polynomial<ecnt::fields::PrimeField>>
    extended_gcd<ecnt::Polynomial<ecnt::fields::PrimeField>>(ecnt::Polynomial<ecnt::fields::PrimeField> a,
                                                              ecnt::Polynomial<ecnt::fields::PrimeField> b);
    template ecnt::Polynomial<ecnt::fields::PrimeField>
    power<ecnt::Polynomial<ecnt::fields::PrimeField>>(ecnt::Polynomial<ecnt::fields::PrimeField> b, long long e);

    template int lift_scalar<int>(long long n, const int &reference);
    template ecnt::fields::PrimeField
    lift_scalar<ecnt::fields::PrimeField>(long long n, const ecnt::fields::PrimeField &reference);
}
