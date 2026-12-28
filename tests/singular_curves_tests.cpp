// Singular Weierstrass curves (Washington, section 2.10).
//   cusp  y^2 = x^3            E_ns(K) = (K, +),  t = x/y
//   node  y^2 = x^2 (x + r^2)  E_ns(K) = K^*            if r is in K
//                              E_ns(K) = norm-1 group   if only r^2 is in K
// Oracle: chord-and-tangent addition, which shares no formula with TRP / DRP.
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>

#include <ecnt/fields/prime_field.hpp>
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/elliptic_curves/singular_curves.hpp>

#include "../src/fields/prime_field.cpp"
#include "../src/polynomials/polynomial.cpp"
#include "../src/polynomials/algorithms.cpp"
#include "../src/elliptic_curves/singular_curves.cpp"

using ecnt::fields::PrimeField;
using ecnt::affine::TRP;
using ecnt::affine::DRP;

namespace {
    using F = PrimeField;

    // F_{p^2} = F_p(sqrt(D)), D a non-square. Small P only.
    template<ull P, ull D>
    struct Fp2 {
        ull a = 0, b = 0;                                   // a + b sqrt(D)
        Fp2() = default;
        explicit Fp2(ull u, ull v = 0) : a(u % P), b(v % P) {}
        friend Fp2 operator+(Fp2 s, Fp2 t) { return Fp2(s.a + t.a, s.b + t.b); }
        friend Fp2 operator-(Fp2 s, Fp2 t) { return Fp2(s.a + P - t.a, s.b + P - t.b); }
        Fp2 operator-() const { return Fp2(P - a, P - b); }
        friend Fp2 operator*(Fp2 s, Fp2 t) { return Fp2(s.a*t.a + D*s.b*t.b, s.a*t.b + s.b*t.a); }
        friend bool operator==(Fp2 s, Fp2 t) { return s.a == t.a && s.b == t.b; }
        Fp2 operator^(long long e) const {
            Fp2 base = *this, r{1};
            if (e < 0) base = inverse();
            for (auto k = e < 0 ? 0ULL - static_cast<ull>(e) : static_cast<ull>(e); k; k >>= 1, base = base*base)
                if (k & 1) r = r*base;
            return r;
        }
        Fp2 inverse() const {
            const ull norm = (a*a + (P - D % P)*(b*b % P)) % P;
            if (!norm) throw std::domain_error("division by zero");
            ull inv = 1;
            for (ull i = 0; i < P - 2; ++i) inv = inv*norm % P;
            return Fp2(a*inv, (P - b)*inv);
        }
        friend Fp2 operator/(Fp2 s, Fp2 t) { return s * t.inverse(); }
    };

    // ---- harness ------------------------------------------------------------
    long checks = 0, failures = 0, printed = 0;

    void report(bool ok, int line, const char *what) {
        ++checks;
        if (!ok) {
            ++failures;
            if (++printed <= 3) std::printf("  FAIL line %d: %s\n", line, what);
        }
    }
#define CHECK(c) report((c), __LINE__, #c)

    template<class Fn>
    bool throws_invalid(Fn fn) {
        try { fn(); } catch (const std::invalid_argument &) { return true; } catch (...) {}
        return false;
    }

    // ---- oracle: y^2 = x^3 + a x^2 (a = 0 is the cusp) ------------------------
    template<class K> struct Pt { bool inf; K x, y; };

    template<class K>
    Pt<K> add(const Pt<K> &P, const Pt<K> &Q, const K &a) {
        if (P.inf) return Q;
        if (Q.inf) return P;
        if (P.x == Q.x && P.y == -Q.y) return {true, P.x, P.y};
        const K m = P.x == Q.x
            ? (P.x*P.x + P.x*P.x + P.x*P.x + a*P.x + a*P.x) / (P.y + P.y)
            : (Q.y - P.y) / (Q.x - P.x);
        const K x = m*m - a - P.x - Q.x;
        return {false, x, m*(P.x - x) - P.y};
    }

    template<class K> Pt<K> neg(const Pt<K> &P) { return {P.inf, P.x, -P.y}; }

    // all non-singular points with coordinates in elems, infinity first
    template<class K>
    std::vector<Pt<K>> curve_points(const std::vector<K> &elems, const K &a) {
        const K zero = a - a;
        std::vector<Pt<K>> out{{true, zero, zero}};
        for (const K &x: elems)
            for (const K &y: elems)
                if (y*y == x*x*(x + a) && !(x == zero && y == zero)) out.push_back({false, x, y});
        return out;
    }

    // every pair and many scalars, for either curve type
    template<class G, class K, class Make>
    void check_group(const std::vector<Pt<K>> &pts, const K &a, long long order, Make make) {
        const G O = make(pts[0]);
        for (const auto &P: pts) {
            const G p = make(P);
            CHECK(-p == make(neg(P)));
            CHECK(p - p == O);
            CHECK(O + p == p);
            CHECK((p - p) + p == p);                        // a computed infinity still works

            Pt<K> up = pts[0], down = pts[0];
            for (long long s = 0; s <= order + 1 && s <= 40; ++s) {
                CHECK(p * s == make(up));
                CHECK(s * p == make(up));
                CHECK(p * -s == make(down));
                up = add(up, P, a);
                down = add(down, neg(P), a);
            }
            CHECK(p * order == O);                          // Lagrange
            const long long big = 1000000000000000007LL;
            CHECK(p * big == p * (big % order));

            for (const auto &Q: pts) {
                CHECK(p + make(Q) == make(add(P, Q, a)));
                CHECK(p - make(Q) == make(add(P, neg(Q), a)));
            }
        }
    }

    // E_ns is cyclic for a node: some point has exactly the full order
    template<class G, class K, class Make>
    bool has_generator(const std::vector<Pt<K>> &pts, long long order, Make make) {
        const G O = make(pts[0]);
        for (const auto &P: pts) {
            const G p = make(P);
            long long k = 1;
            while (k < order && !(p * k == O)) ++k;
            if (k == order && p * k == O) return true;
        }
        return false;
    }

    std::vector<F> elements(ull p) {
        std::vector<F> out;
        for (ull v = 0; v < p; ++v) out.emplace_back(v, p);
        return out;
    }

    TRP<F> cusp(const Pt<F> &P) { return P.inf ? TRP<F>{} : TRP<F>{P.x, P.y}; }

    template<class K>
    DRP<K> node(const Pt<K> &P, const K &r) { return P.inf ? DRP<K>{r} : DRP<K>{P.x, P.y, r}; }

    // ---- simple tests ---------------------------------------------------------
    void test_rejects_cusp() {
        CHECK(throws_invalid([] { TRP<F>(F(0, 7), F(0, 7)); }));              // singular point
        CHECK(throws_invalid([] { TRP<F>(F(1, 7), F(2, 7)); }));              // off the curve
    }

    void test_rejects_node() {
        CHECK(throws_invalid([] { DRP<F>(F(0, 7)); }));                       // triple root
        CHECK(throws_invalid([] { DRP<F>(F(1, 7), F(1, 7), F(1, 7)); }));     // off the curve
        CHECK(throws_invalid([] { DRP<F>(F(0, 7), F(0, 7), F(1, 7)); }));     // singular point
        CHECK(throws_invalid([] { DRP<F>(F(1, 2)); }));                       // char 2: really a cusp
    }

    void test_hand_cusp() {                  // y^2 = x^3 over F_7
        auto at = [](ull x, ull y) { return TRP<F>(F(x, 7), F(y, 7)); };
        const TRP<F> P = at(1, 1);
        CHECK(P + P == at(2, 1));
        CHECK(P + P + P == at(4, 6));
        CHECK(-P == at(1, 6));
        CHECK(P * 7 == TRP<F>{});
    }

    void test_hand_node() {                  // y^2 = x^2 (x + 1) over F_7
        const F r(1, 7);
        auto at = [&](ull x, ull y) { return DRP<F>(F(x, 7), F(y, 7), r); };
        const DRP<F> P = at(3, 1), O{r};
        CHECK(P.iso() == F(5, 7));
        CHECK(P + P == at(1, 4));
        CHECK(P * 3 == at(6, 0));            // the point of order 2
        CHECK(-P == at(3, 6));
        CHECK(P * 6 == O);
    }

    // infinity built while another characteristic was the last one used
    void test_infinity_across_fields() {
        (void) F(1, 3);
        const TRP<F> O;
        const TRP<F> P(F(2, 7), F(1, 7));
        CHECK(O + P == P);
        CHECK(P + O == P);
        CHECK(O - P == -P);
    }

    // ---- complex tests --------------------------------------------------------
    void test_cusp_exhaustive() {
        for (ull p: {2, 3, 5, 7, 11, 101}) {
            const F zero(0, p);
            const auto pts = curve_points(elements(p), zero);
            CHECK(pts.size() == p);                                           // |E_ns| = |K|
            check_group<TRP<F>>(pts, zero, static_cast<long long>(p), cusp);
        }
    }

    void test_node_split() {
        for (ull p: {3, 5, 7, 11, 101}) {
            for (ull rv = 1; rv < p; rv += p > 11 ? 33 : 1) {
                const F r(rv, p), a = r*r;
                const auto pts = curve_points(elements(p), a);
                const long long order = static_cast<long long>(p) - 1;        // |K^*|
                CHECK(pts.size() == p - 1);
                auto make = [&](const Pt<F> &P) { return node(P, r); };
                check_group<DRP<F>>(pts, a, order, make);
                CHECK(has_generator<DRP<F>>(pts, order, make));
                for (const auto &P: pts) {
                    const DRP<F> d = make(P);
                    CHECK(d.inverse_iso(d.iso()) == d);
                }
            }
        }
    }

    // r = sqrt(D) is not in F_p, but the curve and its points are
    template<ull P, ull D>
    void node_nonsplit() {
        using K = Fp2<P, D>;
        const K r(0, 1), a(D);
        std::vector<K> base;
        for (ull v = 0; v < P; ++v) base.emplace_back(v);
        const auto pts = curve_points(base, a);
        CHECK(pts.size() == P + 1);                                           // norm-1 group
        auto make = [&](const Pt<K> &Q) { return node(Q, r); };
        check_group<DRP<K>>(pts, a, P + 1, make);       // == also checks sums stay in F_p
        CHECK(has_generator<DRP<K>>(pts, P + 1, make));
        for (const auto &Q: pts) {
            const K t = make(Q).iso();
            CHECK((t.a*t.a + (P - D)*(t.b*t.b % P)) % P == 1);                // u^2 - D v^2 = 1
        }
    }

    void test_node_nonsplit() {
        node_nonsplit<3, 2>();
        node_nonsplit<5, 2>();
        node_nonsplit<7, 3>();
        node_nonsplit<11, 2>();
        node_nonsplit<101, 2>();
    }

    void test_random_large() {
        constexpr ull p = 1000003;                                            // p = 3 mod 4
        std::mt19937_64 rng(2026);
        auto rnd = [&] { return F(1 + rng() % (p - 1), p); };
        const F zero(0, p);

        for (int i = 0; i < 300; ++i) {
            const long long s = rng() % 1000000000, t = rng() % 1000000000;

            const F u = rnd(), v = rnd();                                     // cusp: (u^2, u^3)
            const Pt<F> P{false, u*u, u*u*u}, Q{false, v*v, v*v*v};
            const TRP<F> a = cusp(P), b = cusp(Q);
            CHECK(a + b == cusp(add(P, Q, zero)));
            CHECK(a * s + a * t == a * (s + t));
            CHECK((a * s) * t == a * (s * t));
            CHECK(a * static_cast<long long>(p) == TRP<F>{});

            const F r = rnd(), r2 = r*r;                                      // node
            auto random_point = [&] {
                for (;;) {
                    const F x = rnd(), w = x + r2, root = w ^ static_cast<long long>((p + 1) / 4);
                    if (root*root == w) return Pt<F>{false, x, x*root};
                }
            };
            const Pt<F> M = random_point(), N = random_point();
            const DRP<F> m = node(M, r), n = node(N, r);
            CHECK(m + n == node(add(M, N, r2), r));
            CHECK(m * s + m * t == m * (s + t));
            CHECK((m * s) * t == m * (s * t));
            CHECK(m * static_cast<long long>(p - 1) == DRP<F>{r});
        }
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
    run("rejects (cusp)", test_rejects_cusp);
    run("rejects (node)", test_rejects_node);
    run("hand cusp", test_hand_cusp);
    run("hand node", test_hand_node);
    run("infinity across fields", test_infinity_across_fields);
    run("cusp exhaustive", test_cusp_exhaustive);
    run("node split", test_node_split);
    run("node non-split", test_node_nonsplit);
    run("random large field", test_random_large);

    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures != 0;
}
