// Elliptic curve tests (Washington, "Elliptic Curves", mainly chapter 2):
// short Weierstrass in affine, projective and Jacobian coordinates, the general
// Weierstrass form, and the general -> short conversion.
// Quartic, characteristic-2 reduced and singular curves have their own tests.
//
// Oracle: add() below. It uses plain integers, so it shares no code with ecnt.
// CHECK is used instead of assert, which disappears in Release builds (NDEBUG).
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>

#include <ecnt/fields/prime_field.hpp>

#include "../src/elliptic_curves/point.cpp"
#include "../src/elliptic_curves/ecgs.cpp"
#include "../src/elliptic_curves/general_point.cpp"
#include "../src/elliptic_curves/ecgg.cpp"
#include "../src/elliptic_curves/projective_point.cpp"
#include "../src/elliptic_curves/projective_ecgs.cpp"
#include "../src/elliptic_curves/jacobian_point.cpp"
#include "../src/elliptic_curves/jacobian_ecgs.cpp"
#include "../src/transformations/weierstrass_interconversions.cpp"

using F = ecnt::fields::PrimeField;
using Affine = ecnt::affine::ECGS<F>;
using General = ecnt::affine::ECGG<F>;
using Projective = ecnt::projective::ECGS<F>;
using Jacobian = ecnt::jacobian::ECGS<F>;

namespace {
    using u64 = unsigned long long;

    // ---- harness ------------------------------------------------------------
    long checks = 0, failures = 0, printed = 0;

    void report(bool ok, int line, const char *what) {
        ++checks;
        if (!ok) {
            ++failures;
            if (++printed <= 3) std::printf("  FAIL line %d: %s\n", line, what);
        }
    }
#define CHECK(cond) report((cond), __LINE__, #cond)

    template<class Fn>
    bool throws_invalid(Fn fn) {
        try { fn(); } catch (const std::invalid_argument &) { return true; } catch (...) {}
        return false;
    }

    // ---- reference arithmetic -------------------------------------------------
    // y^2 + a xy + c y = x^3 + b x^2 + d x + e over F_p, p < 2^20
    struct Curve { u64 p, a, b, c, d, e; };
    struct Pt { bool inf; u64 x, y; };

    u64 power(u64 base, u64 exp, u64 p) {
        u64 r = 1;
        for (base %= p; exp; exp >>= 1, base = base * base % p) if (exp & 1) r = r * base % p;
        return r;
    }
    u64 inv(u64 val, u64 p) { return power(val, p - 2, p); }
    u64 sub(u64 lhs, u64 rhs_val, u64 p) { return (lhs % p + p - rhs_val % p) % p; }
    F el(u64 v, u64 p) { return F(v % p, p); }

    u64 rhs(const Curve &E, u64 x) {
        const u64 p = E.p;
        return (x * x % p * x + E.b * x % p * x + E.d * x + E.e) % p;
    }
    bool on(const Curve &E, u64 x, u64 y) {
        return (y * y + E.a * x % E.p * y + E.c * y) % E.p == rhs(E, x);
    }
    Pt neg(const Curve &E, const Pt &P) {
        if (P.inf) return P;
        return {false, P.x, sub(0, P.y + E.a * P.x + E.c, E.p)};
    }
    Pt add(const Curve &E, const Pt &P, const Pt &Q) {
        const u64 p = E.p;
        if (P.inf) return Q;
        if (Q.inf) return P;
        if (P.x == Q.x && (P.y + Q.y + E.a * P.x + E.c) % p == 0) return {true, 0, 0};
        u64 num, den;
        if (P.x == Q.x) {                                   // tangent
            num = sub(3 * P.x * P.x + 2 * E.b * P.x + E.d, E.a * P.y, p);
            den = (2 * P.y + E.a * P.x + E.c) % p;
        } else {                                            // chord
            num = sub(Q.y, P.y, p);
            den = sub(Q.x, P.x, p);
        }
        const u64 m = num * inv(den, p) % p;
        const u64 nu = sub(P.y, m * P.x, p);
        const u64 x = sub(m * m + E.a * m, E.b + P.x + Q.x, p);
        const u64 y = sub(0, (m + E.a) * x + nu + E.c, p);
        return {false, x, y};
    }
    Pt mul(const Curve &E, Pt P, u64 k) {
        Pt R{true, 0, 0};
        for (; k; k >>= 1, P = add(E, P, P)) if (k & 1) R = add(E, R, P);
        return R;
    }
    std::vector<Pt> points(const Curve &E) {
        std::vector<Pt> out{{true, 0, 0}};
        for (u64 x = 0; x < E.p; ++x)
            for (u64 y = 0; y < E.p; ++y)
                if (on(E, x, y)) out.push_back({false, x, y});
        return out;
    }
    // singular <=> some point of the curve has both partial derivatives zero
    bool singular(const Curve &E) {
        const u64 p = E.p;
        for (u64 x = 0; x < p; ++x)
            for (u64 y = 0; y < p; ++y)
                if (on(E, x, y)
                    && sub(E.a * y, 3 * x * x + 2 * E.b * x + E.d, p) == 0
                    && (2 * y + E.a * x + E.c) % p == 0)
                    return true;
        return false;
    }

    // ---- building library objects ---------------------------------------------
    Affine affine_curve(const Curve &E) { return Affine(el(E.d, E.p), el(E.e, E.p)); }
    Projective projective_curve(const Curve &E) { return Projective(el(E.d, E.p), el(E.e, E.p)); }
    Jacobian jacobian_curve(const Curve &E) { return Jacobian(el(E.d, E.p), el(E.e, E.p)); }
    General general_curve(const Curve &E) {
        return General(el(E.a, E.p), el(E.b, E.p), el(E.c, E.p), el(E.d, E.p), el(E.e, E.p));
    }

    auto affine_point(const Affine &C, u64 p) {
        return [&C, p](const Pt &P) { return P.inf ? C.point() : C.point(el(P.x, p), el(P.y, p)); };
    }
    auto general_point(const General &C, u64 p) {
        return [&C, p](const Pt &P) { return P.inf ? C.point() : C.point(el(P.x, p), el(P.y, p)); };
    }
    // a random representative (l x : l y : l) of the same projective point
    auto projective_point(const Projective &C, u64 p, std::mt19937_64 &rng) {
        return [&C, p, &rng](const Pt &P) {
            const F l = el(1 + rng() % (p - 1), p);
            if (P.inf) return rng() % 2 ? C.point() : C.point(el(0, p), l, el(0, p));
            return C.point(l * el(P.x, p), l * el(P.y, p), l);
        };
    }
    // a random representative (l^2 x : l^3 y : l)
    auto jacobian_point(const Jacobian &C, u64 p, std::mt19937_64 &rng) {
        return [&C, p, &rng](const Pt &P) {
            const F l = el(1 + rng() % (p - 1), p);
            if (P.inf) return rng() % 2 ? C.point() : C.point(l * l, l * l * l, el(0, p));
            return C.point(l * l * el(P.x, p), l * l * l * el(P.y, p), l);
        };
    }

    // identity, inverses, scalars and every pair of points
    template<class Make>
    void check_group(const Curve &E, const std::vector<Pt> &pts, Make make) {
        const auto O = make(pts[0]);
        const long long N = static_cast<long long>(pts.size());
        for (const Pt &pt: pts) {
            const auto P = make(pt);
            CHECK(-P == make(neg(E, pt)));
            CHECK(P.inverse() == -P);
            CHECK(P + O == P);
            CHECK(O + P == P);
            CHECK(P - P == O);

            Pt up = pts[0], down = pts[0];
            for (int k = 0; k <= 9; ++k) {
                CHECK(P * k == make(up));
                CHECK(k * P == make(up));
                CHECK(P * -k == make(down));
                up = add(E, up, pt);
                down = add(E, down, neg(E, pt));
            }
            CHECK(P * N == O);                                   // Lagrange
            CHECK(P * 1000000007LL == P * (1000000007LL % N));

            for (const Pt &qt: pts) {
                const auto Q = make(qt);
                CHECK(P + Q == make(add(E, pt, qt)));
                CHECK(P - Q == make(add(E, pt, neg(E, qt))));
            }
        }
    }

    // ---- short Weierstrass ----------------------------------------------------
    // the F_5 example from the book: (0,1) generates a group of order 9
    void test_book_example() {
        const Curve E{5, 0, 0, 0, 1, 1};
        const std::vector<Pt> multiples{{false,0,1}, {false,4,2}, {false,2,1}, {false,3,4},
                                        {false,3,1}, {false,2,4}, {false,4,3}, {false,0,4}, {true,0,0}};
        CHECK(points(E).size() == 9);
        std::mt19937_64 rng(1);
        const Affine aff = affine_curve(E);
        const General gen = general_curve(E);
        const Projective pr = projective_curve(E);
        const Jacobian j = jacobian_curve(E);
        auto run_chain = [&](auto make) {
            const auto P = make(multiples[0]);
            auto R = P;
            for (std::size_t i = 0; i < multiples.size(); ++i) {
                CHECK(R == make(multiples[i]));
                CHECK(P * static_cast<long long>(i + 1) == make(multiples[i]));
                R = R + P;
            }
        };
        run_chain(affine_point(aff, 5));
        run_chain(general_point(gen, 5));
        run_chain(projective_point(pr, 5, rng));
        run_chain(jacobian_point(j, 5, rng));
    }

    // every short curve over small primes, plus a few over F_101
    void test_short_exhaustive() {
        std::mt19937_64 rng(2);
        auto check_curve = [&](u64 p, u64 A, u64 B) {
            const Curve E{p, 0, 0, 0, A, B};
            if (singular(E)) {
                CHECK(throws_invalid([&] { (void) affine_curve(E); }));
                CHECK(throws_invalid([&] { (void) projective_curve(E); }));
                CHECK(throws_invalid([&] { (void) jacobian_curve(E); }));
                CHECK(throws_invalid([&] { (void) general_curve(E); }));
                return;
            }
            const auto pts = points(E);
            const Affine aff = affine_curve(E);
            const Projective pr = projective_curve(E);
            const Jacobian j = jacobian_curve(E);
            check_group(E, pts, affine_point(aff, p));
            check_group(E, pts, projective_point(pr, p, rng));
            check_group(E, pts, jacobian_point(j, p, rng));
        };
        for (u64 p: {5, 7, 11, 13})
            for (u64 A = 0; A < p; ++A)
                for (u64 B = 0; B < p; ++B) check_curve(p, A, B);
        check_curve(101, 2, 3);
        check_curve(101, 0, 7);        // j = 0
        check_curve(101, 100, 0);      // j = 1728, full 2-torsion
    }

    // Theorem: the points form a group, so addition is associative (section 2.4)
    void test_associativity() {
        for (u64 p: {5, 7, 11})
            for (u64 A = 0; A < p; ++A)
                for (u64 B = 0; B < p; ++B) {
                    const Curve E{p, 0, 0, 0, A, B};
                    if (singular(E)) continue;
                    const Affine C = affine_curve(E);
                    auto make = affine_point(C, p);
                    const auto pts = points(E);
                    for (const Pt &pt: pts)
                        for (const Pt &qt: pts)
                            for (const Pt &rt: pts)
                                CHECK((make(pt) + make(qt)) + make(rt) == make(pt) + (make(qt) + make(rt)));
                }
    }

    // j-invariant (section 2.7)
    void test_j_invariant() {
        for (u64 p: {5, 7, 11, 13, 101}) {
            u64 ns = 2;
            while (power(ns, (p - 1) / 2, p) == 1) ++ns;                   // a non-square
            for (u64 A = 0; A < p; ++A)
                for (u64 B = 0; B < p; ++B) {
                    const Curve E{p, 0, 0, 0, A, B};
                    const u64 disc = (4 * A * A % p * A + 27 * B * B) % p;
                    if (disc == 0) continue;
                    const Affine aff = affine_curve(E);
                    const General gen = general_curve(E);
                    const F j = aff.j_invariant();
                    CHECK(j == el(1728 % p * 4 % p * A % p * A % p * A % p * inv(disc, p), p));
                    CHECK(gen.j_invariant() == j);
                    CHECK(projective_curve(E).j_invariant() == j);
                    CHECK(jacobian_curve(E).j_invariant() == j);
                    CHECK((j == el(0, p)) == (A == 0));
                    CHECK((j == el(1728, p)) == (B == 0));
                    CHECK(aff.determinant() == el(disc, p));                // 4A^3 + 27B^2
                    CHECK(gen.determinant() == el(sub(0, 16 * disc, p), p)); // -16 (4A^3 + 27B^2)

                    // (mu^4 A, mu^6 B): isomorphic over F_p
                    const u64 mu = 1 + (A + 2 * B) % (p - 1);
                    const Curve same{p, 0, 0, 0, A * power(mu, 4, p) % p, B * power(mu, 6, p) % p};
                    CHECK(affine_curve(same).j_invariant() == j);
                    CHECK(aff.isomorphic(affine_curve(same)));
                    // quadratic twist: isomorphic only over the algebraic closure
                    const Curve twist{p, 0, 0, 0, A * ns % p * ns % p, B * ns % p * ns % p * ns % p};
                    CHECK(aff.isomorphic(affine_curve(twist)));
                    if (p < 20 || (A < 3 && B < 3)) {
                        CHECK(points(same).size() == points(E).size());
                        CHECK(points(E).size() + points(twist).size() == 2 * p + 2);
                    }
                }
        }
    }

    // ---- general Weierstrass --------------------------------------------------
    Curve nth_curve(u64 p, u64 n) {
        Curve E{p, 0, 0, 0, 0, 0};
        for (u64 *coeff: {&E.a, &E.b, &E.c, &E.d, &E.e}) { *coeff = n % p; n /= p; }
        return E;
    }

    // every general curve over F_2, F_3, F_5, a sample over F_7
    void test_general_exhaustive() {
        for (u64 p: {2, 3, 5, 7}) {
            const u64 total = p * p * p * p * p;
            for (u64 n = 0; n < total; ++n) {
                const Curve E = nth_curve(p, n);
                if (singular(E)) {
                    CHECK(throws_invalid([&] { (void) general_curve(E); }));
                    continue;
                }
                const General C = general_curve(E);
                CHECK(C.determinant() != el(0, p));
                if (p < 7 || n % 11 == 0) check_group(E, points(E), general_point(C, p));
            }
        }
    }

    // x = u^2 x' + r, y = u^3 y' + u^2 s x' + t preserves j and the group law
    void test_change_of_variables() {
        std::mt19937_64 rng(3);
        for (u64 p: {2, 3, 5, 7, 101}) {
            for (int i = 0; i < 150; ++i) {
                const Curve E = nth_curve(p, rng() % (p * p * p * p * p));
                if (singular(E)) continue;
                const u64 u = 1 + rng() % (p - 1), r = rng() % p, s = rng() % p, t = rng() % p;
                const u64 ui = inv(u, p);
                auto scale = [&](u64 v, int k) { return v % p * power(ui, k, p) % p; };
                const Curve E2{p,
                    scale(E.a + 2 * s, 1),
                    scale(sub(E.b + 3 * r, s * E.a + s * s, p), 2),
                    scale(E.c + r * E.a + 2 * t, 3),
                    scale(sub(E.d + 2 * r * E.b + 3 * r * r, s * E.c + (t + r * s) * E.a + 2 * s * t, p), 4),
                    scale(sub(E.e + r * E.d + r * r * E.b + r * r * r, t * E.c + t * t + r * t * E.a, p), 6)};
                const General C = general_curve(E), C2 = general_curve(E2);
                CHECK(C.j_invariant() == C2.j_invariant());
                CHECK(C.isomorphic(C2));

                auto move = [&](const Pt &P) -> Pt {
                    if (P.inf) return P;
                    const u64 dx = sub(P.x, r, p);
                    return {false, scale(dx, 2), scale(sub(P.y, s * dx + t, p), 3)};
                };
                auto m1 = general_point(C, p);
                auto m2 = general_point(C2, p);                     // point() checks the equation
                const auto pts = points(E);
                CHECK(pts.size() == points(E2).size());
                for (std::size_t k = 0; k < pts.size(); k += p > 20 ? 7 : 1)
                    for (std::size_t l = 0; l < pts.size(); l += p > 20 ? 7 : 1) {
                        const auto R = m1(pts[k]) + m1(pts[l]);
                        const Pt image = R.is_infinity()
                            ? Pt{true, 0, 0}
                            : move(add(E, pts[k], pts[l]));
                        CHECK(R == m1(add(E, pts[k], pts[l])));
                        CHECK(m2(move(pts[k])) + m2(move(pts[l])) == m2(image));
                    }
            }
        }
    }

    // ---- general -> short (characteristic > 3) --------------------------------
    void test_conversion() {
        for (u64 p: {5, 7, 101}) {
            const u64 total = p * p * p * p * p;
            const u64 step = p == 5 ? 1 : p == 7 ? 13 : total / 60 + 1;
            for (u64 n = 0; n < total; n += step) {
                const Curve E = nth_curve(p, n);
                if (singular(E)) continue;
                const General C = general_curve(E);
                const Affine S = ecnt::affine::general_to_short_weistrass_curve(C);
                CHECK(S.j_invariant() == C.j_invariant());

                const u64 ap = (E.b + E.a * E.a % p * inv(4, p)) % p;
                auto move = [&](const Pt &P) {      // complete the square, then the cube
                    if (P.inf) return S.point();
                    return S.point(el(P.x + ap * inv(3, p), p),
                                   el(P.y + (E.a * P.x + E.c) % p * inv(2, p), p));
                };
                const auto pts = points(E);
                auto make = general_point(C, p);
                const std::size_t skip = p > 20 ? 9 : 1;
                for (std::size_t k = 0; k < pts.size(); k += skip)
                    for (std::size_t l = 0; l < pts.size(); l += skip)
                        CHECK(move(pts[k]) + move(pts[l]) == move(add(E, pts[k], pts[l])));
                for (const Pt &P: pts)
                    CHECK(ecnt::affine::general_to_short_weistrass_point(C, S, make(P)) == move(P));
            }
        }
        for (u64 p: {2, 3}) {
            const General C(el(1, p), el(0, p), el(0, p), el(0, p), el(1, p));
            CHECK(throws_invalid([&] { (void) ecnt::affine::general_to_short_weistrass_curve(C); }));
        }
    }

    // ---- large field -----------------------------------------------------------
    void test_random_large() {
        constexpr u64 p = 1000003;                                   // p = 3 mod 4
        std::mt19937_64 rng(4);
        auto random_point = [&](const Curve &E) {
            for (;;) {   // (2y + a x + c)^2 = (a x + c)^2 + 4 rhs(x)
                const u64 x = rng() % p, lin = (E.a * x + E.c) % p;
                const u64 w = (lin * lin + 4 * rhs(E, x)) % p, root = power(w, (p + 1) / 4, p);
                if (root * root % p == w) return Pt{false, x, sub(root, lin, p) * inv(2, p) % p};
            }
        };
        for (int i = 0; i < 150; ++i) {
            const bool is_short = i % 2;
            const Curve E{p, is_short ? 0 : rng() % p, is_short ? 0 : rng() % p, is_short ? 0 : rng() % p,
                          rng() % p, rng() % p};
            if (is_short && (4 * E.d * E.d % p * E.d + 27 * E.e * E.e) % p == 0) continue;
            const Pt pt = random_point(E), qt = random_point(E);
            const long long k = static_cast<long long>(rng() >> 2), l = static_cast<long long>(rng() >> 2);
            auto check = [&](auto make) {
                const auto P = make(pt), Q = make(qt);
                CHECK(P + Q == make(add(E, pt, qt)));
                CHECK(P + P == make(add(E, pt, pt)));
                CHECK(P * k == make(mul(E, pt, static_cast<u64>(k))));
                CHECK(P * -k == -(P * k));
                CHECK(P * k + P * l == P * (k + l));
            };
            const General gen = general_curve(E);
            check(general_point(gen, p));
            if (!is_short) continue;
            const Affine aff = affine_curve(E);
            const Projective pr = projective_curve(E);
            const Jacobian j = jacobian_curve(E);
            check(affine_point(aff, p));
            check(projective_point(pr, p, rng));
            check(jacobian_point(j, p, rng));
        }
    }

    // ---- guards ---------------------------------------------------------------
    void test_rejected_inputs() {
        const Curve E{101, 0, 0, 0, 2, 3};
        const Affine aff = affine_curve(E);
        const General gen = general_curve(E);
        const Projective pr = projective_curve(E);
        const Jacobian j = jacobian_curve(E);
        auto f = [](u64 v) { return el(v, 101); };

        CHECK(throws_invalid([&] { (void) aff.point(f(1), f(1)); }));
        CHECK(throws_invalid([&] { (void) gen.point(f(1), f(1)); }));
        CHECK(throws_invalid([&] { (void) pr.point(f(1), f(1), f(1)); }));
        CHECK(throws_invalid([&] { (void) j.point(f(1), f(1), f(1)); }));
        CHECK(throws_invalid([&] { (void) pr.point(f(0), f(0), f(0)); }));   // not a point
        CHECK(throws_invalid([&] { (void) j.point(f(0), f(0), f(0)); }));    // not a point

        for (u64 p: {2, 3}) {                          // short form needs char > 3
            CHECK(throws_invalid([&] { (void) Affine(el(1, p), el(1, p)); }));
            CHECK(throws_invalid([&] { (void) Projective(el(1, p), el(1, p)); }));
            CHECK(throws_invalid([&] { (void) Jacobian(el(1, p), el(1, p)); }));
        }
    }

    // equal curves, different objects: their points must not mix
    void test_cross_curve() {
        const Curve E{101, 0, 0, 0, 2, 3};
        const Pt P{false, 95, 49};
        std::mt19937_64 rng(5);
        auto check = [&](auto make1, auto make2) {
            const auto pt = make1(P), qt = make2(P);
            CHECK(!(pt == qt));
            CHECK(throws_invalid([&] { (void) (pt + qt); }));
            CHECK(throws_invalid([&] { (void) (pt - qt); }));
        };
        const Affine aff1 = affine_curve(E), aff2 = affine_curve(E);
        const General gen1 = general_curve(E), gen2 = general_curve(E);
        const Projective p1 = projective_curve(E), p2 = projective_curve(E);
        const Jacobian j1 = jacobian_curve(E), j2 = jacobian_curve(E);
        CHECK(aff1 == aff2);
        CHECK(gen1 == gen2);
        CHECK(p1 == p2);
        CHECK(j1 == j2);
        check(affine_point(aff1, 101), affine_point(aff2, 101));
        check(general_point(gen1, 101), general_point(gen2, 101));
        check(projective_point(p1, 101, rng), projective_point(p2, 101, rng));
        check(jacobian_point(j1, 101, rng), jacobian_point(j2, 101, rng));
    }

    void test_accessors() {
        const Curve E{101, 0, 0, 0, 2, 3};
        const Affine aff = affine_curve(E);
        const General gen = general_curve(E);
        const auto [x, y] = affine_point(aff, 101)({false, 95, 49}).get_coordinates();
        CHECK(x == el(95, 101) && y == el(49, 101));
        const auto P = general_point(gen, 101)({false, 95, 49});
        CHECK(!P.is_infinity() && P.x_coordinate() == el(95, 101) && P.y_coordinate() == el(49, 101));
        CHECK(gen.point().is_infinity());
        const auto [a, b, c, d, e] = gen.coefficients();
        CHECK(a == el(0, 101) && b == el(0, 101) && c == el(0, 101) && d == el(2, 101) && e == el(3, 101));
    }

    // infinity must stay equal to infinity even if another field was used meanwhile
    void test_infinity_across_fields() {
        const Curve E{101, 0, 0, 0, 2, 3};
        const Pt P{false, 95, 49};
        std::mt19937_64 rng(6);
        auto check = [&](auto make) {
            const auto pt = make(P);
            (void) el(1, 7);                        // unrelated work in F_7
            const auto O = make({true, 0, 0});
            CHECK(pt + (-pt) == O);
            CHECK(pt * 0 == O);
        };
        const Affine aff = affine_curve(E);
        const General gen = general_curve(E);
        const Projective pr = projective_curve(E);
        const Jacobian j = jacobian_curve(E);
        check(affine_point(aff, 101));
        check(general_point(gen, 101));
        check(projective_point(pr, 101, rng));
        check(jacobian_point(j, 101, rng));
    }

    void run(const char *name, void (*test)()) {
        const long before = failures;
        printed = 0;
        try {
            test();
        } catch (const std::exception &ex) {
            ++failures;
            std::printf("  unexpected exception: %s\n", ex.what());
        }
        std::printf("%-24s %s\n", name, failures == before ? "ok" : "FAILED");
        std::fflush(stdout);
    }
}

int main() {
    run("book example (F_5)", test_book_example);
    run("accessors", test_accessors);
    run("rejected inputs", test_rejected_inputs);
    run("cross-curve guards", test_cross_curve);
    run("infinity across fields", test_infinity_across_fields);
    run("short exhaustive", test_short_exhaustive);
    run("associativity", test_associativity);
    run("j-invariant and twists", test_j_invariant);
    run("general exhaustive", test_general_exhaustive);
    run("change of variables", test_change_of_variables);
    run("general -> short", test_conversion);
    run("random large field", test_random_large);

    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures != 0;
}
