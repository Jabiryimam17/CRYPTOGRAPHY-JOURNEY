// Tests for ecnt::Matrix.
// Oracle: reference() below multiplies plain integers mod p.
// CHECK replaces assert, which disappears in Release builds (NDEBUG).
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>

#include <ecnt/fields/prime_field.hpp>
#include <ecnt/matrix/matrix.hpp>

using ecnt::Matrix;
using ecnt::fields::PrimeField;

namespace {
    using F = PrimeField;
    using M = Matrix<F>;
    using u64 = unsigned long long;
    using Grid = std::vector<std::vector<u64>>;

    // ---- harness --------------------------------------------------------------
    long checks = 0, failures = 0, printed = 0;

    void report(bool ok, int line, const char *what) {
        ++checks;
        if (!ok) {
            ++failures;
            if (++printed <= 3) std::printf("  FAIL line %d: %s\n", line, what);
        }
    }
#define CHECK(...) report((__VA_ARGS__), __LINE__, #__VA_ARGS__)

    template<class Fn>
    bool throws_invalid(Fn fn) {
        try { fn(); } catch (const std::invalid_argument &) { return true; } catch (...) {}
        return false;
    }

    // ---- helpers ----------------------------------------------------------------
    F el(u64 v, u64 p) { return F(v % p, p); }

    Grid random_grid(std::mt19937_64 &rng, u64 p, size_t n, size_t m) {
        Grid g(n, std::vector<u64>(m));
        for (auto &row: g)
            for (u64 &v: row) v = rng() % p;
        return g;
    }

    M make(const Grid &g, u64 p) {
        M result(g.size(), g[0].size(), el(0, p));
        for (size_t i = 0; i < result.rows(); ++i)
            for (size_t j = 0; j < result.cols(); ++j) result(i, j) = el(g[i][j], p);
        return result;
    }

    Grid reference(const Grid &a, const Grid &b, u64 p) {   // p < 2^32
        Grid c(a.size(), std::vector<u64>(b[0].size(), 0));
        for (size_t i = 0; i < a.size(); ++i)
            for (size_t k = 0; k < b.size(); ++k)
                for (size_t j = 0; j < b[0].size(); ++j) c[i][j] = (c[i][j] + a[i][k] * b[k][j]) % p;
        return c;
    }

    // checks each entry's value AND field
    bool equals(const M &m, const Grid &g, u64 p) {
        if (m.rows() != g.size() || m.cols() != g[0].size()) return false;
        for (size_t i = 0; i < m.rows(); ++i)
            for (size_t j = 0; j < m.cols(); ++j)
                if (m(i, j).characterstic != p || m(i, j).value() != g[i][j]) return false;
        return true;
    }

    // ---- simple tests -------------------------------------------------------------
    void test_construction() {
        const Matrix<int> a(2, 3, 7);
        CHECK(a.rows() == 2 && a.cols() == 3);
        CHECK(a(0, 0) == 7 && a(1, 2) == 7);
        const Matrix<int> b({{1, 2}, {3, 4}});
        CHECK(b(0, 1) == 2 && b(1, 0) == 3);
        CHECK(b.row(1) == std::vector<int>{3, 4});
        CHECK(Matrix<int>::identity(2, 1) == Matrix<int>({{1, 0}, {0, 1}}));
        CHECK(b != a);
        CHECK(throws_invalid([] { Matrix<int> m({{1, 2}, {3}}); }));              // ragged
        CHECK(throws_invalid([] { Matrix<int> m(std::vector<std::vector<int>>{}); }));
    }

    void test_add_sub_scale() {
        const Matrix<int> a({{1, 2}, {3, 4}}), b({{5, 6}, {7, 8}});
        CHECK(a + b == Matrix<int>({{6, 8}, {10, 12}}));
        CHECK(a - b == Matrix<int>({{-4, -4}, {-4, -4}}));
        CHECK(a * 3 == Matrix<int>({{3, 6}, {9, 12}}));
    }

    void test_hand_products() {
        const Matrix<int> a({{1, 2}, {3, 4}}), b({{5, 6}, {7, 8}}), ab({{19, 22}, {43, 50}});
        CHECK(a * b == ab);
        CHECK(a.multiply_naive(b) == ab);
        CHECK(a.multiply_strassen(b, 1) == ab);
        CHECK(a.multiply_blocked(b, 1, 1) == ab);

        const Matrix<int> c({{1, 2, 3}, {4, 5, 6}}), d({{7, 8}, {9, 10}, {11, 12}});
        const Matrix<int> cd({{58, 64}, {139, 154}});
        CHECK(c * d == cd);
        CHECK(c.multiply_strassen(d, 1) == cd);
        CHECK(c.multiply_blocked(d, 1, 1) == cd);

        const M x = make({{1, 2}, {3, 4}}, 7), y = make({{5, 6}, {7, 8}}, 7);     // over F_7
        CHECK(equals(x.multiply_strassen(y, 1), {{5, 1}, {1, 1}}, 7));
    }

    void test_blocks() {
        const Matrix<int> a({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}});
        CHECK(a.block(1, 1, 2, 2) == Matrix<int>({{5, 6}, {8, 9}}));
        CHECK(a.block(2, 2, 2, 2) == Matrix<int>({{9, 0}, {0, 0}}));             // past the edge
        Matrix<int> c(3, 3, 0);
        c.set_block(2, 2, Matrix<int>({{1, 2}, {3, 4}}));                         // clipped
        CHECK(c == Matrix<int>({{0, 0, 0}, {0, 0, 0}, {0, 0, 1}}));
    }

    void test_shape_errors() {
        const Matrix<int> a(2, 3, 1), b(2, 3, 1);
        CHECK(throws_invalid([&] { (void) (a * b); }));
        CHECK(throws_invalid([&] { (void) a.multiply_naive(b); }));
        CHECK(throws_invalid([&] { (void) a.multiply_strassen(b); }));
        CHECK(throws_invalid([&] { (void) a.multiply_blocked(b, 2); }));
        const Matrix<int> c(3, 2, 1);
        CHECK(throws_invalid([&] { (void) a.multiply_blocked(c, 0); }));          // width 0
        CHECK(throws_invalid([&] { (void) (a + c); }));
        CHECK(throws_invalid([&] { (void) (a - c); }));
    }

    void test_empty_shapes() {   // (2 x 0)(0 x 3) is the 2 x 3 zero matrix
        const Matrix<int> a(2, 0, 0), b(0, 3, 0), zero(2, 3, 0);
        CHECK(a * b == zero);
        CHECK(a.multiply_naive(b) == zero);
        CHECK(a.multiply_strassen(b, 1) == zero);
        CHECK(a.multiply_blocked(b, 2, 1) == zero);
        const Matrix<int> c(0, 2, 0), d(2, 3, 1);
        CHECK(c * d == Matrix<int>(0, 3, 0));
    }

    // ---- complex tests -----------------------------------------------------------
    // one product, every algorithm
    void check_all(const Grid &a, const Grid &b, u64 p) {
        const M A = make(a, p), B = make(b, p);
        const Grid c = reference(a, b, p);
        CHECK(equals(A * B, c, p));
        CHECK(equals(A.multiply_naive(B), c, p));
        for (size_t cutoff: {1, 2, 3}) CHECK(equals(A.multiply_strassen(B, cutoff), c, p));
        for (size_t width: {size_t{1}, size_t{2}, A.cols(), B.cols() + 2})
            CHECK(equals(A.multiply_blocked(B, width, 1), c, p));
    }

    void test_exhaustive_2x2() {   // every pair of 2 x 2 matrices over F_2 and F_3
        for (u64 p: {2, 3}) {
            const u64 n = p * p * p * p;
            auto nth = [&](u64 k) {
                return Grid{{k % p, k / p % p}, {k / p / p % p, k / p / p / p}};
            };
            for (u64 i = 0; i < n; ++i)
                for (u64 j = 0; j < n; ++j) check_all(nth(i), nth(j), p);
        }
    }

    void test_all_small_shapes() {   // every (n x m)(m x q) with sizes 1..9
        std::mt19937_64 rng(1);
        for (u64 p: {2, 101})
            for (size_t n = 1; n <= 9; ++n)
                for (size_t m = 1; m <= 9; ++m)
                    for (size_t q = 1; q <= 9; ++q)
                        check_all(random_grid(rng, p, n, m), random_grid(rng, p, m, q), p);
    }

    void test_random_large() {
        std::mt19937_64 rng(2);
        const u64 p = 2147483647;   // 2^31 - 1
        struct Shape { size_t n, m, q; };
        for (auto [n, m, q]: {Shape{64, 64, 64}, {65, 65, 65}, {70, 70, 150}, {100, 7, 90},
                              {3, 130, 5}, {150, 40, 40}, {129, 129, 129}}) {
            const Grid a = random_grid(rng, p, n, m), b = random_grid(rng, p, m, q);
            const M A = make(a, p), B = make(b, p);
            const Grid c = reference(a, b, p);
            CHECK(equals(A * B, c, p));                       // default algorithm
            CHECK(equals(A.multiply_strassen(B, 8), c, p));
            CHECK(equals(A.multiply_blocked(B, m, 8), c, p));
        }
    }

    // Freivalds: C = AB is checked with C v == A (B v), which is far cheaper than AB
    void test_freivalds() {
        std::mt19937_64 rng(3);
        const u64 p = 1000003;
        auto verify = [&](const M &A, const M &B, const M &C) {
            for (int i = 0; i < 5; ++i) {
                const M v = make(random_grid(rng, p, B.cols(), 1), p);
                CHECK(C.multiply_naive(v) == A.multiply_naive(B.multiply_naive(v)));
            }
        };
        const M A = make(random_grid(rng, p, 200, 200), p), B = make(random_grid(rng, p, 200, 200), p);
        verify(A, B, A * B);
        // Brent-Kung's shape, (m x m)(m x m^2), as in polynomial composition
        const M S = make(random_grid(rng, p, 40, 40), p), W = make(random_grid(rng, p, 40, 1600), p);
        verify(S, W, S.multiply_blocked(W, 40, 8));
    }

    void test_algebra() {
        std::mt19937_64 rng(4);
        const u64 p = 101;
        for (int i = 0; i < 60; ++i) {
            const size_t n = 1 + rng() % 12, m = 1 + rng() % 12, q = 1 + rng() % 12, r = 1 + rng() % 12;
            const M A = make(random_grid(rng, p, n, m), p), B = make(random_grid(rng, p, m, q), p);
            const M B2 = make(random_grid(rng, p, m, q), p), C = make(random_grid(rng, p, q, r), p);
            const F s = el(rng(), p);
            CHECK(M::identity(n, el(1, p)).multiply_strassen(A, 2) == A);
            CHECK(A.multiply_strassen(M::identity(m, el(1, p)), 2) == A);
            CHECK(A.multiply_strassen(B, 2).multiply_strassen(C, 2)
                  == A.multiply_strassen(B.multiply_strassen(C, 2), 2));
            CHECK(A * (B + B2) == A * B + A * B2);
            CHECK((B - B2) + B2 == B);
            CHECK((A * s) * B == (A * B) * s);
        }
    }

    void test_int_entries() {   // negative entries over a ring that is not a field
        std::mt19937 rng(5);
        for (int i = 0; i < 200; ++i) {
            const size_t n = 1 + rng() % 10, m = 1 + rng() % 10, q = 1 + rng() % 10;
            Matrix<int> a(n, m, 0), b(m, q, 0);
            for (size_t x = 0; x < n; ++x)
                for (size_t y = 0; y < m; ++y) a(x, y) = static_cast<int>(rng() % 201) - 100;
            for (size_t x = 0; x < m; ++x)
                for (size_t y = 0; y < q; ++y) b(x, y) = static_cast<int>(rng() % 201) - 100;
            CHECK(a.multiply_strassen(b, 1) == a.multiply_naive(b));
        }
    }

    // using another field in between must not leak into the padding or the zeros
    void test_two_fields() {
        std::mt19937_64 rng(6);
        const u64 p = 101;
        const Grid a = random_grid(rng, p, 5, 3), b = random_grid(rng, p, 3, 7);
        const M A = make(a, p), B = make(b, p);
        const Grid c = reference(a, b, p);
        auto other = [] { (void) F(1, 7); };
        other(); CHECK(equals(A.multiply_naive(B), c, p));
        other(); CHECK(equals(A.multiply_strassen(B, 1), c, p));
        other(); CHECK(equals(A.multiply_blocked(B, 3, 1), c, p));
        other(); CHECK(equals(A.block(4, 2, 2, 2), {{a[4][2], 0}, {0, 0}}, p));
        other(); CHECK(equals(M::identity(3, el(1, p)), {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, p));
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
        std::printf("%-20s %s\n", name, failures == before ? "ok" : "FAILED");
        std::fflush(stdout);
    }
}

int main() {
    run("construction", test_construction);
    run("add, sub, scale", test_add_sub_scale);
    run("hand products", test_hand_products);
    run("blocks", test_blocks);
    run("shape errors", test_shape_errors);
    run("empty shapes", test_empty_shapes);
    run("all 2x2 products", test_exhaustive_2x2);
    run("all small shapes", test_all_small_shapes);
    run("random large", test_random_large);
    run("Freivalds", test_freivalds);
    run("algebra laws", test_algebra);
    run("int entries", test_int_entries);
    run("two fields at once", test_two_fields);

    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures != 0;
}
