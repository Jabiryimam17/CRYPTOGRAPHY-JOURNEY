#include <cstdio>
#include <stdexcept>

#include <ecnt/fields/prime_field.hpp>
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/polynomials/polynomial.hpp>
#include <ecnt/polynomials/polynomialmod.hpp>

using ecnt::fields::PrimeField;
using ecnt::Polynomial;
using ecnt::PolynomialMod;

namespace {
    long checks = 0, failures = 0, printed = 0;

    void report(bool ok, int line, const char *what) {
        ++checks;
        if (!ok) {
            ++failures;
            if (++printed <= 3) std::printf("  FAIL line %d: %s\n", line, what);
        }
    }
#define CHECK(...) report((__VA_ARGS__), __LINE__, #__VA_ARGS__)

    template<class Ex, class Fn>
    bool throws(Fn fn) {
        try { fn(); } catch (const Ex &) { return true; } catch (...) {}
        return false;
    }

    bool is_prime(unsigned long long n) {
        if (n < 2) return false;
        for (unsigned long long d = 2; d * d <= n; ++d) {
            if (n % d == 0) return false;
        }
        return true;
    }

    void test_algorithms() {
        {
            auto g = ecnt::algorithms::gcd(54, 24);
            CHECK(g == 6);
        }

        {
            auto res = ecnt::algorithms::extended_gcd(99, 78);
            CHECK(res.g == 3);
            CHECK(99 * res.u + 78 * res.v == res.g);
        }

        {
            auto p = ecnt::algorithms::power(3, 5);
            CHECK(p == 243);
        }

        {
            auto inv = ecnt::algorithms::modular_inverse(3, 11);
            CHECK(inv == 4);
            CHECK(3 * inv % 11 == 1);
        }

        CHECK(throws<std::domain_error>([] {
            (void) ecnt::algorithms::modular_inverse(2, 4);
        }));

        {
            std::vector<int> values{2, 3, 2};
            std::vector<int> modules{3, 5, 7};
            auto x = ecnt::algorithms::CRT(values, modules);
            CHECK(x % 3 == 2);
            CHECK(x % 5 == 3);
            CHECK(x % 7 == 2);
        }

        CHECK(throws<std::invalid_argument>([] {
            (void) ecnt::algorithms::CRT(std::vector<int>{1, 2}, std::vector<int>{3});
        }));
    }

    void test_prime_field() {
        constexpr unsigned long long p = 2;
        CHECK(is_prime(p));

        PrimeField a(1, p);
        PrimeField b(1, p);
        PrimeField z(0, p);
        PrimeField one(1, p);

        CHECK(a + b == z);
        CHECK(a - b == z);
        CHECK(a * b == one);
        CHECK(-a == a);
        CHECK((a ^ 5) == one);
        CHECK((a / b) == one);
        CHECK(a.inverse() == one);

        CHECK(throws<std::domain_error>([&] {
            (void) z.inverse();
        }));
    }

    void test_polynomial() {
        {
            Polynomial<int> p(std::vector<int>{1, 2, 3});
            CHECK(p.degree() == 2);
            CHECK(p.evaluate(2) == 17);
        }

        {
            Polynomial<int> p(std::vector<int>{1, 2, 3});
            Polynomial<int> q(std::vector<int>{3, 0, 1});
            auto sum = p + q;
            CHECK(sum == Polynomial<int>(std::vector<int>{4, 2, 4}));

            auto diff = p - q;
            CHECK(diff == Polynomial<int>(std::vector<int>{-2, 2, 2}));

            auto prod = p * q;
            CHECK(prod == Polynomial<int>(std::vector<int>{3, 6, 10, 2, 3}));
        }

        {
            Polynomial<int> p(std::vector<int>{2, -1, 3});
            auto scaled = p * 2;
            CHECK(scaled == Polynomial<int>(std::vector<int>{4, -2, 6}));
        }

        {
            Polynomial<int> dividend(std::vector<int>{1, -3, 2});
            Polynomial<int> divisor(std::vector<int>{-1, 1});
            auto quotient = dividend / divisor;
            auto remainder = dividend % divisor;
            CHECK(quotient == Polynomial<int>(std::vector<int>{-1, 2}));
            CHECK(remainder == Polynomial<int>(0));
        }
        // {
        //     Polynomial<int> dividend(std::vector<int>{2, 1, 0});
        //     Polynomial<int> divisor(std::vector<int>{5, 0});
        //     auto quotient = dividend / divisor;
        //     auto remainder = dividend % divisor;
        //     assert(quotient == Polynomial<int>(std::vector<int>{-1, 2}));
        //     assert(remainder == Polynomial<int>(0));
        // }

        CHECK(throws<std::domain_error>([] {
            Polynomial<int> p(std::vector<int>{1, 2, 3});
            (void) (p / Polynomial<int>(0));
        }));
    }

    void test_polynomial_mod() {
        constexpr unsigned long long p = 2;
        CHECK(is_prime(p));

        using PFPoly = Polynomial<PrimeField>;
        PFPoly mod(std::vector<PrimeField>{PrimeField(1, p), PrimeField(1, p), PrimeField(1, p)});

        {
            PolynomialMod<PrimeField> a(
                PFPoly(std::vector<PrimeField>{PrimeField(1, p), PrimeField(0, p), PrimeField(1, p), PrimeField(1, p)}),
                mod
            );
            PolynomialMod<PrimeField> b(PrimeField(1, p), mod);

            auto c = a + b;
            auto d = c - b;
            CHECK(d == a);

            auto e = a * b;
            CHECK(e == a);
        }

        {
            PolynomialMod<PrimeField> a(
                PFPoly(std::vector<PrimeField>{PrimeField(0, p), PrimeField(1, p)}),
                mod
            );
            auto sq = a * a;
            CHECK(sq.degree() <= 1);
        }

        CHECK(throws<std::domain_error>([] {
            (void) PolynomialMod<PrimeField>(PrimeField(1, p), PFPoly(PrimeField(0, p)));
        }));
    }

    void run(const char *name, const char *description, void (*test)()) {
        const long before_checks = checks;
        const long before_failures = failures;
        printed = 0;
        try {
            test();
        } catch (const std::exception &ex) {
            ++failures;
            std::printf("  unexpected exception: %s\n", ex.what());
        }
        const long run_checks = checks - before_checks;
        std::printf("%-16s %-52s %s (%ld checks)\n",
                    name, description, failures == before_failures ? "ok" : "FAILED", run_checks);
        std::fflush(stdout);
    }
}

int main() {
    run("algorithms", "gcd, extended_gcd, power, modular_inverse, CRT", test_algorithms);
    run("prime_field", "F_2 ops, powers, division, zero inverse", test_prime_field);
    run("polynomial", "degree, evaluate, +, -, *, scale, /, %, div-by-zero", test_polynomial);
    run("polynomial_mod", "F_2[x]/(x^2+x+1) ops, degree bound, zero modulus", test_polynomial_mod);
    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures != 0;
}
