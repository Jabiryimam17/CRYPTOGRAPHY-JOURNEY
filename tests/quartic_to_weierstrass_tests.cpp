#include <cstdio>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <ecnt/fields/prime_field.hpp>
#include <ecnt/polynomials/polynomial.hpp>
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/elliptic_curves/ecgg.hpp>
#include <ecnt/elliptic_curves/general_point.hpp>
#include <ecnt/elliptic_curves/quartic_curve.hpp>
#include <ecnt/transformations/quartic_to_weierstrass.hpp>

#include "../src/fields/prime_field.cpp"
#include "../src/polynomials/polynomial.cpp"
#include "../src/polynomials/algorithms.cpp"
#include "../src/elliptic_curves/general_point.cpp"
#include "../src/elliptic_curves/ecgg.cpp"
#include "../src/elliptic_curves/quartic_curve.cpp"
#include "../src/transformations/quartic_to_weierstrass.cpp"

using ecnt::Polynomial;
using ecnt::fields::PrimeField;
using namespace ecnt::affine;

namespace {
    using Q = QuarticCurve<PrimeField>;
    using Pt = QPoint<PrimeField>;
    using GE = ECGG<PrimeField>;
    using GP = GPoint<PrimeField>;
    using Poly = Polynomial<PrimeField>;

    ull P = 101;   // modulus of the test that is running

    PrimeField f(long long v) {
        const auto m = static_cast<long long>(P);
        return PrimeField(static_cast<ull>((v % m + m) % m), P);
    }

    // ---- adapters: the only places that depend on your signatures ----------
    GP to_point(const Q &C, const GE &E, const Pt &X, const Pt &B) {
        return quartic_to_weierstrass_points(C, E, X, B);
    }
    bool is_inf(const GP &R) { return R.is_infinity(); }
    PrimeField gx(const GP &R) { return R.x_coordinate(); }
    PrimeField gy(const GP &R) { return R.y_coordinate(); }

    // ---- harness ------------------------------------------------------------
    long checks = 0, failures = 0;

    void report(bool ok, int line, const char *what) {
        ++checks;
        if (!ok && ++failures <= 10) std::printf("FAIL line %d (P=%llu): %s\n", line, P, what);
    }
#define CHECK(c) report((c), __LINE__, #c)

    template<class Fn>
    bool throws_invalid(Fn fn) {
        try { fn(); } catch (const std::invalid_argument &) { return true; } catch (...) {}
        return false;
    }

    bool on_E(const GE &E, PrimeField x, PrimeField y) {
        try { E.point(x, y); return true; } catch (const std::invalid_argument &) { return false; }
    }

    // genus 1  <=>  squarefree of degree 3 or 4
    bool genus_one(const Q &C) {
        Poly g{std::vector<PrimeField>{C.e, C.d, C.c, C.b, C.a}};
        if (g.degree() < 3) return false;
        return ecnt::algorithms::extended_gcd(g, g.dx()).g.degree() == 0;
    }

    // j(E) must equal the invariant of the quartic (characteristic > 3)
    bool j_matches(const Q &C, const GE &E) {
        auto [a, b, c, d, e] = C;
        PrimeField I = f(12)*a*e - f(3)*b*d + c*c;
        PrimeField J = f(72)*a*c*e + f(9)*b*c*d - f(27)*a*d*d - f(27)*b*b*e - f(2)*c*c*c;
        return E.j_invariant() * (f(4)*(I^3) - J*J) == f(6912)*(I^3);
    }

    Pt inverse(const Q &C, const Pt &B, PrimeField x, PrimeField y) {
        auto [a, b, c, d, e] = C.shift_curve(B.x);
        PrimeField q = B.y;
        if (q == f(0)) {
            PrimeField u = d / x;
            return Pt{u + B.x, y*u*u/d};
        }
        PrimeField u = (f(2)*q*(x + c) - d*d/(f(2)*q)) / y;
        return Pt{u + B.x, -q + u*(u*x - d)/(f(2)*q)};
    }

    // one curve, one base point, one point
    void check_map(const Q &C, const GE &E, const Pt &B, const Pt &X) {
        GP R = to_point(C, E, X, B);
        const bool is_base = X.x == B.x && X.y == B.y;
        CHECK(is_inf(R) == is_base);
        if (is_base || is_inf(R)) return;
        CHECK(on_E(E, gx(R), gy(R)));
        if (B.y == f(0) ? gx(R) != f(0) : gy(R) != f(0)) {
            Pt Y = inverse(C, B, gx(R), gy(R));
            CHECK(Y.x == X.x && Y.y == X.y);
        }
    }

    // ---- easy tests ----------------------------------------------------------
    void test_shift() {
        Q s = Q{f(1), f(0), f(0), f(0), f(0)}.shift_curve(f(1));
        CHECK(s.a == f(1) && s.b == f(4) && s.c == f(6) && s.d == f(4) && s.e == f(1));
        Q C{f(3), f(1), f(4), f(1), f(5)};
        Q l = C.shift_curve(f(7)).shift_curve(f(9)), r = C.shift_curve(f(16));
        CHECK(l.a == r.a && l.b == r.b && l.c == r.c && l.d == r.d && l.e == r.e);
    }

    void test_determinant() {   // y^2 = x^3 - 4x has discriminant 4096
        CHECK((GE{f(0), f(0), f(0), f(-4), f(0)}.determinant() == f(4096)));
    }

    void test_rejects() {
        Q C{f(1), f(0), f(0), f(0), f(1)};
        GE E = quartic_to_weierstrass_curves(C, Pt{f(0), f(1)});
        CHECK(throws_invalid([&] { quartic_to_weierstrass_curves(C, Pt{f(0), f(2)}); }));
        CHECK(throws_invalid([&] { to_point(C, E, Pt{f(0), f(2)}, Pt{f(0), f(1)}); }));
        Q S{f(1), f(0), f(1), f(0), f(0)};
        CHECK(throws_invalid([&] { quartic_to_weierstrass_curves(S, Pt{f(0), f(0)}); }));
    }

    void test_known_curves() {
        CHECK((quartic_to_weierstrass_curves(Q{f(1), f(0), f(0), f(0), f(1)}, Pt{f(0), f(1)})
               == GE{f(0), f(0), f(0), f(-4), f(0)}));
        PrimeField a2 = -(f(1) / f(4));
        CHECK((quartic_to_weierstrass_curves(Q{f(1), f(0), f(0), f(1), f(1)}, Pt{f(0), f(1)})
               == GE{f(1), a2, f(0), f(-4), f(-4)*a2}));
        CHECK((quartic_to_weierstrass_curves(Q{f(1), f(0), f(0), f(0), f(-1)}, Pt{f(1), f(0)})
               == GE{f(0), f(6), f(0), f(16), f(16)}));
    }

    void test_special_points() {
        Q C{f(1), f(0), f(0), f(1), f(1)};
        GE EC = quartic_to_weierstrass_curves(C, Pt{f(0), f(1)});
        CHECK(is_inf(to_point(C, EC, Pt{f(0), f(1)}, Pt{f(0), f(1)})));
        GP R = to_point(C, EC, Pt{f(0), f(-1)}, Pt{f(0), f(1)});
        CHECK(!is_inf(R) && gx(R) == f(1)/f(4) && gy(R) == -(f(1)/f(4)));
        Q D{f(1), f(0), f(0), f(0), f(-1)};
        GE ED = quartic_to_weierstrass_curves(D, Pt{f(1), f(0)});
        GP T = to_point(D, ED, Pt{f(-1), f(0)}, Pt{f(1), f(0)});
        CHECK(gx(T) == f(-2) && gy(T) == f(0));
    }

    void test_polynomial_fixes() {
        Poly c{f(7)};
        CHECK(c.dx() == Poly{f(0)});
        CHECK(c.dx().degree() == 0);

        Poly x{std::vector<PrimeField>{f(0), f(1)}};
        CHECK((ecnt::algorithms::power(x, 0) == Poly{f(1)}));
        CHECK((ecnt::algorithms::power(x, 3) == Poly{std::vector<PrimeField>{f(0), f(0), f(0), f(1)}}));

        Poly a{std::vector<PrimeField>{f(1), f(1)}};
        Poly b{std::vector<PrimeField>{f(2), f(1)}};
        auto res = ecnt::algorithms::extended_gcd(a, b);
        CHECK(res.g.degree() == 0);
        CHECK(a * res.u + b * res.v == res.g);
    }

    // ---- complex tests -------------------------------------------------------
    // every genus-1 quartic over F_P, every base point, every point
    void test_exhaustive() {
        long long total = 1;
        for (int i = 0; i < 5; ++i) total *= static_cast<long long>(P);

        for (long long n = 0; n < total; ++n) {
            long long t = n;
            auto next = [&] { PrimeField v = f(t % static_cast<long long>(P)); t /= static_cast<long long>(P); return v; };
            PrimeField a = next(), b = next(), c = next(), d = next(), e = next();
            Q C{a, b, c, d, e};
            if (!genus_one(C)) continue;

            std::vector<Pt> points;
            for (ull u = 0; u < P; ++u)
                for (ull v = 0; v < P; ++v)
                    if (Pt X{f(u), f(v)}; C.check_point(X)) points.push_back(X);

            for (const Pt &B : points) {
                try {
                    GE E = quartic_to_weierstrass_curves(C, B);
                    CHECK(E.determinant() != f(0));
                    if (P > 3) CHECK(j_matches(C, E));
                    std::set<std::pair<ull, ull>> seen;
                    for (const Pt &X : points) {
                        check_map(C, E, B, X);
                        GP R = to_point(C, E, X, B);
                        if (!is_inf(R)) CHECK(seen.insert({gx(R).value(), gy(R).value()}).second);
                    }
                } catch (const std::exception &ex) {
                    ++checks;
                    if (++failures <= 10)
                        std::printf("EXCEPTION P=%llu curve=(%llu,%llu,%llu,%llu,%llu) base=(%llu,%llu): %s\n",
                                    P, a.value(), b.value(), c.value(), d.value(), e.value(),
                                    B.x.value(), B.y.value(), ex.what());
                }
            }
        }
    }

    void test_random_large() {
        std::mt19937_64 rng(12345);
        auto rnd = [&] { return f(static_cast<long long>(rng() % P)); };

        for (int i = 0; i < 2000; ++i) {
            PrimeField a = rnd(), b = rnd(), c = rnd(), d = rnd(), p = rnd();
            PrimeField q = i % 5 ? rnd() : f(0);
            PrimeField e = q*q - (a*(p^4) + b*(p^3) + c*(p^2) + d*p);
            Q C{a, b, c, d, e};
            if (!genus_one(C)) continue;

            Pt B{p, q};
            GE E = quartic_to_weierstrass_curves(C, B);
            CHECK(j_matches(C, E));
            for (int found = 0; found < 10;) {
                PrimeField u = rnd();
                PrimeField rhs = a*(u^4) + b*(u^3) + c*(u^2) + d*u + e;
                PrimeField v = rhs ^ static_cast<long long>((P + 1) / 4);   // P = 3 mod 4
                if (v*v != rhs || u == p) continue;
                ++found;
                check_map(C, E, B, Pt{u, v});
                check_map(C, E, B, Pt{u, -v});
            }
        }
    }

    void run(const char *name, ull modulus, void (*test)()) {
        P = modulus;
        const long before = failures;
        try {
            test();
        } catch (const std::exception &ex) {
            ++failures;
            std::printf("unexpected exception: %s\n", ex.what());
        }
        std::printf("%-16s P=%-8llu %s\n", name, modulus, failures == before ? "ok" : "FAILED");
        std::fflush(stdout);
    }
}

int main() {
    run("shift", 101, test_shift);
    run("determinant", 101, test_determinant);
    run("rejects", 101, test_rejects);
    run("known_curves", 101, test_known_curves);
    run("special_points", 101, test_special_points);
    run("polynomial_fixes", 101, test_polynomial_fixes);
    run("random_large", 1000003, test_random_large);
    run("exhaustive", 3, test_exhaustive);
    run("exhaustive", 5, test_exhaustive);
    run("exhaustive", 7, test_exhaustive);
    // run("exhaustive", 11, test_exhaustive);   // thorough but slow

    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures != 0;
}
