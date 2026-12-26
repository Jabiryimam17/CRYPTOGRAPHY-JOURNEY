// Tests for quartic -> Weierstrass (Theorem 2.17).
// Build: g++ -std=c++20 -O2 -I<your include dir> test_quartic.cpp
#include <cstdio>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>
// Change this to the header that holds your two conversion functions.
// #include <ecnt/elliptic_curves/quartic_to_weierstrass.hpp>

#include "ecnt/transformations/quartic_to_weierstrass.hpp"

#include "../src/fields/prime_field.cpp"
#include "../src/polynomials/polynomial.cpp"
#include "../src/polynomials/algorithms.cpp"
#include "../src/elliptic_curves/general_point.cpp"
#include "../src/elliptic_curves/ecgg.cpp"
#include "../src/elliptic_curves/quartic_curve.cpp"
#include "../src/transformations/quartic_to_weierstrass.cpp"

using namespace ecnt::affine;

// ---- test field F_P -------------------------------------------------------
template<long P> struct Fp {
    long v;
    Fp(long x = 0) : v((x % P + P) % P) {}
    friend Fp operator+(Fp a, Fp b) { return a.v + b.v; }
    friend Fp operator-(Fp a, Fp b) { return a.v - b.v; }
    friend Fp operator*(Fp a, Fp b) { return a.v * b.v; }
    Fp operator-() const { return -v; }
    Fp pow(long n) const { Fp r = 1, b = *this; for (; n; n >>= 1, b = b*b) if (n & 1) r = r*b; return r; }
    friend Fp operator/(Fp a, Fp b) {
        if (b.v == 0) throw std::domain_error("division by zero");
        return a * b.pow(P - 2);
    }
    friend bool operator==(Fp a, Fp b) { return a.v == b.v; }
};

// ---- ADAPTERS: match these to your GPoint ---------------------------------
template<class F> bool is_inf(const GPoint<F>& R) { return R.inf; }
template<class F> F gx(const GPoint<F>& R) { return R.x; }
template<class F> F gy(const GPoint<F>& R) { return R.y; }

// ---- harness --------------------------------------------------------------
static long checks = 0, failures = 0;
#define CHECK(c) do { ++checks; if (!(c) && ++failures <= 10) std::printf("FAIL line %d: %s\n", __LINE__, #c); } while (0)
template<class Fn> bool throws_invalid(Fn f) {
    try { f(); } catch (const std::invalid_argument&) { return true; } catch (...) {}
    return false;
}

// ---- helpers --------------------------------------------------------------
template<class F> bool same(const ECGG<F>& E, F a1, F a2, F a3, F a4, F a6) {
    auto [ea,eb,ec,ed, ee]{E.coefficients()};
    return ea == a1 && eb == a2 && ec == a3 && ed == a4 && ee == a6;
}
template<class F> bool on_E(const ECGG<F>& E, F x, F y) {
    auto [ea, eb, ec, ed, ee]{E.coefficients()};
    return y*y + ea*x*y + ec*y == x*x*x + eb*x*x + ed*x + ee;
}
template<class F> F disc(const ECGG<F>& E) {
    auto [ea, eb, ec, ed, ee]{E.coefficients()};
    F b2 = ea*ea + F(4)*eb, b4 = F(2)*ed + ea*ec, b6 = ec*ec + F(4)*ee;
    F b8 = ea*ea*ee + F(4)*eb*ee - ea*ec*ed + eb*ec*ec - ed*ed;
    return -(b2*b2*b8) - F(8)*b4*b4*b4 - F(27)*b6*b6 + F(9)*b2*b4*b6;
}
// squarefree polynomial of degree 3 or 4  <=>  genus 1
template<long P> bool genus_one(const QuarticCurve<Fp<P>>& C) {
    using F = Fp<P>; using Poly = std::vector<F>;            // low degree first
    auto trim = [](Poly& f) { while (!f.empty() && f.back() == F(0)) f.pop_back(); };
    Poly f{C.e, C.d, C.c, C.b, C.a}; trim(f);
    if (f.size() < 4) return false;
    Poly g; for (size_t i = 1; i < f.size(); ++i) g.push_back(F((long)i) * f[i]); trim(g);
    while (!g.empty()) {
        while (f.size() >= g.size()) {
            F k = f.back() / g.back(); size_t s = f.size() - g.size();
            for (size_t i = 0; i < g.size(); ++i) f[s+i] = f[s+i] - k*g[i];
            f.pop_back(); trim(f);
        }
        std::swap(f, g);
    }
    return f.size() == 1;
}
// Jacobian invariant of v^2 = quartic (characteristic > 3)
template<class F> bool j_matches(const QuarticCurve<F>& C, const ECGG<F>& E) {
    auto [a,b,c,d,e] = C;
    auto [ea, eb, ec, ed, ee]{E.coefficients()};
    F I = F(12)*a*e - F(3)*b*d + c*c;
    F J = F(72)*a*c*e + F(9)*b*c*d - F(27)*a*d*d - F(27)*b*b*e - F(2)*c*c*c;
    F b2 = ea*ea + F(4)*eb, b4 = F(2)*ed + ea*ec, c4 = b2*b2 - F(24)*b4;
    return c4*c4*c4 * (F(4)*I*I*I - J*J) == F(6912)*I*I*I * disc(E);
}
// inverse map of the theorem, used for round trips
template<class F> QPoint<F> inverse(const QuarticCurve<F>& C, const QPoint<F>& B, F x, F y) {
    auto [a,b,c,d,e] = C.shift_curve(B.x);
    F q = B.y;
    if (q == F(0)) { F u = d/x; return {u + B.x, y*u*u/d}; }
    F u = (F(2)*q*(x + c) - d*d/(F(2)*q)) / y;
    return {u + B.x, -q + u*(u*x - d)/(F(2)*q)};
}

// ---- easy tests -----------------------------------------------------------
using F = Fp<101>;
using Q = QuarticCurve<F>;
using Pt = QPoint<F>;

void test_shift() {
    Q s = Q{1,0,0,0,0}.shift_curve(1);                       // (u+1)^4
    CHECK(s.a == F(1) && s.b == F(4) && s.c == F(6) && s.d == F(4) && s.e == F(1));
    Q C{3,1,4,1,5};
    Q l = C.shift_curve(7).shift_curve(9), r = C.shift_curve(16);
    CHECK(l.a == r.a && l.b == r.b && l.c == r.c && l.d == r.d && l.e == r.e);
}
void test_rejects() {
    Q C{1,0,0,0,1};                                          // v^2 = u^4 + 1
    CHECK(throws_invalid([&]{ quartic_to_weierstrass_curves(C, Pt{0,2}); }));
    CHECK(throws_invalid([&]{ quartic_to_weierstrass_points(C, Pt{0,2}, Pt{0,1}); }));
    Q S{1,0,1,0,0};                                          // v^2 = u^4 + u^2
    CHECK(throws_invalid([&]{ quartic_to_weierstrass_curves(S, Pt{0,0}); }));
}
void test_known_curves() {
    // y^2 = x^3 - 4x
    CHECK(same<F>(quartic_to_weierstrass_curves(Q{1,0,0,0,1}, Pt{0,1}), 0, 0, 0, -4, 0));
    // v^2 = u^4 + u + 1
    F a2 = -(F(1)/F(4));
    CHECK(same<F>(quartic_to_weierstrass_curves(Q{1,0,0,1,1}, Pt{0,1}), 1, a2, 0, -4, F(-4)*a2));
    // q = 0 with p != 0: catches use of unshifted c or d
    CHECK(same<F>(quartic_to_weierstrass_curves(Q{1,0,0,0,-1}, Pt{1,0}), 0, 6, 0, 16, 16));
}
void test_special_points() {
    Q C{1,0,0,1,1};
    CHECK(is_inf(quartic_to_weierstrass_points(C, Pt{0,1}, Pt{0,1})));
    auto R = quartic_to_weierstrass_points(C, Pt{0,-1}, Pt{0,1});
    CHECK(!is_inf(R) && gx(R) == F(1)/F(4) && gy(R) == -(F(1)/F(4)));
    Q D{1,0,0,0,-1};
    CHECK(is_inf(quartic_to_weierstrass_points(D, Pt{1,0}, Pt{1,0})));
    auto T = quartic_to_weierstrass_points(D, Pt{-1,0}, Pt{1,0});   // u = -2
    CHECK(gx(T) == F(-2) && gy(T) == F(0));
}

// ---- complex tests --------------------------------------------------------
// Every genus-1 curve over F_P, every base point, every point.
template<long P> void test_exhaustive() {
    using G = Fp<P>;
    std::vector<long> roots(P, 0);
    for (long v = 0; v < P; ++v) roots[v*v % P]++;
    long total = P*P*P*P*P;
    for (long n = 0; n < total; ++n) {
        long t = n; auto next = [&]{ G r(t % P); t /= P; return r; };
        G a = next(), b = next(), c = next(), d = next(), e = next();
        QuarticCurve<G> C{a,b,c,d,e};
        if (!genus_one<P>(C)) continue;
        std::vector<QPoint<G>> pts;
        for (long u = 0; u < P; ++u)
            for (long v = 0; v < P; ++v)
                if (C.check_point({u, v})) pts.push_back({u, v});
        // rational points at infinity on the smooth model
        long at_inf = a == G(0) ? 1 : (roots[a.v] ? 2 : 0);
        for (const auto& B : pts) {
            auto E = quartic_to_weierstrass_curves(C, B);
            CHECK(!(disc(E) == G(0)));
            if constexpr (P > 3) CHECK(j_matches(C, E));
            long nE = 1;                                     // counts infinity
            for (long x = 0; x < P; ++x)
                for (long y = 0; y < P; ++y) nE += on_E<G>(E, x, y);
            CHECK(nE == (long)pts.size() + at_inf);          // isomorphic => same count
            std::set<std::pair<long,long>> seen;
            for (const auto& X : pts) {
                auto R = quartic_to_weierstrass_points(C, X, B);
                bool base = X.x == B.x && X.y == B.y;
                CHECK(is_inf(R) == base);
                if (base) continue;
                CHECK(on_E<G>(E, gx(R), gy(R)));
                CHECK(seen.insert({gx(R).v, gy(R).v}).second);   // injective
                bool q0 = B.y == G(0);
                if (q0 ? !(gx(R) == G(0)) : !(gy(R) == G(0))) {
                    auto Y = inverse<G>(C, B, gx(R), gy(R));
                    CHECK(Y.x == X.x && Y.y == X.y);
                }
            }
        }
    }
}
// Random curves over a large field (P = 3 mod 4, so sqrt is one power).
void test_random_large(int rounds) {
    constexpr long P = 1000003;
    using G = Fp<P>;
    std::mt19937_64 rng(12345);
    auto rnd = [&]{ return G((long)(rng() % P)); };
    for (int i = 0; i < rounds; ++i) {
        G a = rnd(), b = rnd(), c = rnd(), d = rnd(), p = rnd();
        G q = i % 5 ? rnd() : G(0);                          // force q = 0 often
        G e = q*q - (a*p*p*p*p + b*p*p*p + c*p*p + d*p);
        QuarticCurve<G> C{a,b,c,d,e};
        if (!genus_one<P>(C)) continue;
        QPoint<G> B{p, q};
        auto E = quartic_to_weierstrass_curves(C, B);
        CHECK(j_matches(C, E));
        for (int found = 0; found < 10; ) {
            G u = rnd(), f = a*u*u*u*u + b*u*u*u + c*u*u + d*u + e, v = f.pow((P+1)/4);
            if (!(v*v == f) || u == p) continue;
            ++found;
            for (G w : {v, -v}) {
                auto R = quartic_to_weierstrass_points(C, {u, w}, B);
                CHECK(!is_inf(R) && on_E<G>(E, gx(R), gy(R)));
            }
        }
    }
}

int main() {
    try {
        test_shift();
        test_rejects();
        test_known_curves();
        test_special_points();
        test_exhaustive<3>();
        test_exhaustive<5>();
        test_exhaustive<7>();
        test_exhaustive<11>();
        test_random_large(100);
    } catch (const std::exception& ex) {
        std::printf("unexpected exception: %s\n", ex.what());
        return 1;
    }
    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures != 0;
}