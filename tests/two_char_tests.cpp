#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>

#include <ecnt/fields/prime_field.hpp>
#include <ecnt/elliptic_curves/ecgg.hpp>
#include <ecnt/elliptic_curves/general_point.hpp>
#include <ecnt/elliptic_curves/two_char_ec.hpp>
#include <ecnt/elliptic_curves/two_char_point.hpp>
#include <ecnt/transformations/two_char_interconversions.hpp>

#include "../src/fields/prime_field.cpp"
#include "../src/polynomials/polynomial.cpp"
#include "../src/polynomials/algorithms.cpp"
#include "../src/elliptic_curves/general_point.cpp"
#include "../src/elliptic_curves/ecgg.cpp"
#include "../src/elliptic_curves/two_char_ec.cpp"
#include "../src/elliptic_curves/two_char_point.cpp"
#include "../src/transformations/two_char_interconversions.cpp"

using ecnt::fields::PrimeField;
using namespace ecnt::affine;

namespace {
    // GF(2^M). Bits of v are polynomial coefficients, POLY is irreducible of degree M.
    template<int M, unsigned POLY>
    struct GF {
        static constexpr unsigned q = 1u << M;
        unsigned v = 0;
        GF() = default;
        explicit GF(unsigned long long x) : v(static_cast<unsigned>(x)) {}
        static GF el(unsigned i) { return GF(i); }

        friend GF operator+(GF a, GF b) { return GF(a.v ^ b.v); }
        friend GF operator-(GF a, GF b) { return a + b; }
        GF operator-() const { return *this; }
        friend GF operator*(GF a, GF b) {
            unsigned r = 0;
            for (; b.v; b.v >>= 1) {
                if (b.v & 1) r ^= a.v;
                a.v <<= 1;
                if (a.v & q) a.v ^= POLY;
            }
            return GF(r);
        }
        GF operator^(long long exp) const {
            GF r{1}, base{*this};
            for (; exp; exp >>= 1, base = base * base) if (exp & 1) r = r * base;
            return r;
        }
        friend GF operator/(GF a, GF b) {
            if (!b.v) throw std::domain_error("division by zero");
            return a * (b ^ (static_cast<long long>(q) - 2));
        }
        friend bool operator==(GF a, GF b) { return a.v == b.v; }
    };

    using F4 = GF<2, 0b111>;
    using F8 = GF<3, 0b1011>;
    using F16 = GF<4, 0b10011>;
    using F8192 = GF<13, 0x201B>;

    // element number i of a field
    template<class F> F el(unsigned i) { return F::el(i); }
    template<> PrimeField el<PrimeField>(unsigned i) { return PrimeField(i, 2); }

    long checks = 0, failures = 0;

    void report(bool ok, int line, const char *what) {
        ++checks;
        if (!ok && ++failures <= 10) std::printf("FAIL line %d: %s\n", line, what);
    }
#define CHECK(cond) report((cond), __LINE__, #cond)

    template<class Fn>
    bool throws_invalid(Fn fn) {
        try { fn(); } catch (const std::invalid_argument &) { return true; } catch (...) {}
        return false;
    }

    // compare any two points of the same curve as GPoints
    template<class F> bool same(const GPoint<F> &p, const GPoint<F> &q) { return p == q; }

    // ---- simple tests --------------------------------------------------------
    void test_constructors() {
        const F4 o{0}, l{1}, w{2};
        CHECK(throws_invalid([&] { TZECG<F4>{o, l, l}; }));             // c = 0
        CHECK(throws_invalid([&] { TNECG<F4>{w, o}; }));                // e = 0
        CHECK(throws_invalid([&] { TECGG<F4>{o, w, o, l, l}; }));       // a = c = 0
        CHECK((TNECG<F4>{o, w}.j_invariant() == l / w));
        CHECK((TZECG<F4>{w, l, l}.j_invariant() == o));
    }

    void test_hand_supersingular() {   // y^2 + y = x^3 over F_4
        const F4 o{0}, l{1}, w{2}, w_sq{3};
        TZECG<F4> E{l, o, o};
        TZPoint<F4> P{l, w, &E}, minus_P{l, w_sq, &E};
        CHECK(same<F4>(P.doublep(), minus_P));                          // order 3
        CHECK((P * 3).is_infinity());
        CHECK(same<F4>(P * -1, minus_P));
    }

    void test_hand_ordinary() {        // y^2 + xy = x^3 + 1 over F_2: cyclic of order 4
        const F4 o{0}, l{1};
        TNECG<F4> E{o, l};
        TNPoint<F4> P{l, o, &E}, T{o, l, &E};
        CHECK(same<F4>(P.doublep(), T));
        CHECK(T.doublep().is_infinity());                               // x = 0
        CHECK((P * 4).is_infinity());
        CHECK((P * 0).is_infinity());
        CHECK(same<F4>(P * -1, TNPoint<F4>{l, l, &E}));
        CHECK(same<F4>(3 * P, P * -1));
    }

    // ---- complex tests -------------------------------------------------------
    // all checks for one general curve and the listed finite points
    template<class F>
    void check_points(TECGG<F> &E, std::vector<TPoint<F>> pts, long long group_order) {
        pts.push_back(TPoint<F>{&E});
        auto reduce = [&](const TPoint<F> &P) -> GPoint<F> {
            if (E.ordinary()) return nreduce_two_point(P);
            return zreduce_two_point(P);
        };

        for (const auto &P: pts) {
            const GPoint<F> rP = reduce(P);

            // map there and back
            if (E.ordinary()) CHECK(same<F>(raise_two_point(nreduce_two_point(P), E), P));
            else CHECK(same<F>(raise_two_point(zreduce_two_point(P), E), P));

            // specialised doubling vs generic addition
            const GPoint<F> twice = rP + rP;
            if (E.ordinary()) CHECK(same<F>(nreduce_two_point(P).doublep(), twice));
            else CHECK(same<F>(zreduce_two_point(P).doublep(), twice));

            // scalar multiplication vs repeated addition on the general curve
            GPoint<F> up = E.point(), down = E.point();
            for (int k = 0; k <= 9; ++k) {
                CHECK(same<F>(P * k, up));
                CHECK(same<F>(P * -k, down));
                up = up + P;
                down = down - P;
            }

            // Lagrange
            CHECK((P * group_order).is_infinity());

            // the change of variables is a group homomorphism
            for (const auto &Q: pts)
                CHECK(same<F>(reduce(TPoint<F>{P + Q}), rP + reduce(Q)));
        }
    }

    template<class F>
    void test_curve(unsigned q, F a, F b, F c, F d, F e) {
        const F zero = a - a;
        auto on_curve = [&](F x, F y) {
            return y * y + a * x * y + c * y == x * x * x + b * x * x + d * x + e;
        };

        // independent singularity test: a point where both partial derivatives vanish
        bool singular = false;
        std::vector<std::pair<F, F>> xy;
        for (unsigned i = 0; i < q; ++i)
            for (unsigned j = 0; j < q; ++j) {
                const F x = el<F>(i), y = el<F>(j);
                if (!on_curve(x, y)) continue;
                xy.emplace_back(x, y);
                if (a * y + x * x + d == zero && a * x + c == zero) singular = true;
            }

        if (singular) {
            CHECK(throws_invalid([&] { TECGG<F>{a, b, c, d, e}; }));
            return;
        }

        TECGG<F> E{a, b, c, d, e};
        CHECK(E.j_invariant() == E.reduced()->j_invariant());   // checks e of the reduction

        const long long N = static_cast<long long>(xy.size()) + 1;
        CHECK((N - q - 1) * (N - q - 1) <= 4LL * q);            // Hasse

        std::vector<TPoint<F>> pts;
        for (const auto &[x, y]: xy) pts.push_back(TPoint<F>{E.point(x, y)});
        check_points(E, pts, N);
    }

    template<class F>
    void test_exhaustive(unsigned q) {
        const unsigned long total = 1ul * q * q * q * q * q;
        for (unsigned long n = 0; n < total; ++n) {
            unsigned long t = n;
            auto next = [&] { F v = el<F>(t % q); t /= q; return v; };
            const F a = next(), b = next(), c = next(), d = next(), e = next();
            try {
                test_curve<F>(q, a, b, c, d, e);
            } catch (const std::exception &ex) {
                ++checks;
                if (++failures <= 10) std::printf("EXCEPTION q=%u curve #%lu: %s\n", q, n, ex.what());
            }
        }
    }

    void test_random_f16() {
        std::mt19937 rng(1);
        auto r = [&] { return F16(rng() % 16); };
        for (int i = 0; i < 2000; ++i) {
            F16 a = i % 2 ? r() : F16(0), b = r(), c = r(), d = r(), e = r();
            test_curve<F16>(16, a, b, c, d, e);
        }
    }

    // associativity of the generic law in characteristic 2
    void test_associativity_f4() {
        for (unsigned n = 0; n < 1024; ++n) {
            auto coeff = [&](int i) { return F4((n >> (2 * i)) & 3); };
            try {
                TECGG<F4> E{coeff(0), coeff(1), coeff(2), coeff(3), coeff(4)};
                std::vector<GPoint<F4>> pts{E.point()};
                for (unsigned x = 0; x < 4; ++x)
                    for (unsigned y = 0; y < 4; ++y)
                        try { pts.push_back(E.point(F4(x), F4(y))); } catch (const std::invalid_argument &) {}
                for (auto &P: pts)
                    for (auto &Q: pts)
                        for (auto &R: pts) CHECK(same<F4>((P + Q) + R, P + (Q + R)));
            } catch (const std::invalid_argument &) {}                   // singular
        }
    }

    // large field: random points and large scalars
    void test_large_field() {
        using F = F8192;
        std::mt19937_64 rng(7);
        auto r = [&] { return F(rng() % F::q); };

        // y with y^2 + b y = c, if there is one (M odd: half-trace)
        auto solve = [](F b, F c, F &y) {
            if (b == F(0)) { y = c ^ (F::q / 2); return 1; }
            const F d = c / (b * b);
            F z = d, p = d;
            for (int i = 1; i <= 6; ++i) { p = p ^ 4; z = z + p; }
            if (!(z * z + z == d)) return 0;
            y = b * z;
            return 2;
        };

        for (int i = 0; i < 40; ++i) {
            F a = i % 2 ? r() : F(0), b = r(), c = r(), d = r(), e = r();
            try {
                TECGG<F> E{a, b, c, d, e};
                auto rhs = [&](F x) { return x * x * x + b * x * x + d * x + e; };
                long long N = 1;
                for (unsigned x = 0; x < F::q; ++x) {
                    F y;
                    N += solve(a * F(x) + c, rhs(F(x)), y);
                }
                CHECK((N - F::q - 1) * (N - F::q - 1) <= 4LL * F::q);
                CHECK(E.j_invariant() == E.reduced()->j_invariant());

                for (int found = 0; found < 5;) {
                    F x = r(), y;
                    if (!solve(a * x + c, rhs(x), y)) continue;
                    ++found;
                    TPoint<F> P{E.point(x, y)};
                    CHECK((P * N).is_infinity());
                    const long long s = static_cast<long long>(rng() >> 2), t = static_cast<long long>(rng() >> 2);
                    CHECK(same<F>(P * s, P * (s % N)));
                    CHECK(same<F>(P * s + P * t, P * (s + t)));
                    CHECK(same<F>((P * 1234) * 5678, P * (1234LL * 5678)));
                }
            } catch (const std::invalid_argument &) {}                   // singular
        }
    }

    void run(const char *name, void (*test)()) {
        const long before = failures;
        try {
            test();
        } catch (const std::exception &ex) {
            ++failures;
            std::printf("unexpected exception: %s\n", ex.what());
        }
        std::printf("%-22s %s\n", name, failures == before ? "ok" : "FAILED");
        std::fflush(stdout);
    }
}

int main() {
    run("constructors", test_constructors);
    run("hand supersingular", test_hand_supersingular);
    run("hand ordinary", test_hand_ordinary);
    run("F2 (your PrimeField)", [] { test_exhaustive<PrimeField>(2); });
    run("exhaustive F4", [] { test_exhaustive<F4>(4); });
    run("exhaustive F8", [] { test_exhaustive<F8>(8); });
    run("random F16", test_random_f16);
    run("associativity F4", test_associativity_f4);
    run("large field F8192", test_large_field);

    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures != 0;
}
