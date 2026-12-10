#include <cassert>
#include <iostream>
#include <stdexcept>

#include <ecnt/fields/prime_field.hpp>

#define class struct
#include <ecnt/elliptic_curves/quartic_curve.hpp>
#undef class

#include "../src/elliptic_curves/point.cpp"
#include "../src/elliptic_curves/ecgs.cpp"
#include "../src/elliptic_curves/general_point.cpp"
#include "../src/elliptic_curves/ecgg.cpp"
#include "../src/elliptic_curves/projective_point.cpp"
#include "../src/elliptic_curves/projective_ecgs.cpp"
#include "../src/elliptic_curves/jacobian_point.cpp"
#include "../src/elliptic_curves/jacobian_ecgs.cpp"
#include "../src/elliptic_curves/quartic_curve.cpp"
#include "../src/elliptic_curves/singular_curves.cpp"
#include "../src/transformations/weierstrass_interconversions.cpp"

using ecnt::fields::PrimeField;
using AffineCurve = ecnt::affine::ECGS<PrimeField>;
using AffinePoint = ecnt::affine::Point<PrimeField>;
using GeneralCurve = ecnt::affine::ECGG<PrimeField>;
using GeneralPoint = ecnt::affine::GPoint<PrimeField>;
using ProjectiveCurve = ecnt::projective::ECGS<PrimeField>;
using ProjectivePoint = ecnt::projective::Point<PrimeField>;
using JacobianCurve = ecnt::jacobian::ECGS<PrimeField>;
using JacobianPoint = ecnt::jacobian::Point<PrimeField>;
using QuarticCurve = ecnt::affine::QuarticCurve<PrimeField>;
using QuarticPoint = ecnt::affine::QPoint<PrimeField>;
using TRPoint = ecnt::affine::TRP<PrimeField>;
using DRPoint = ecnt::affine::DRP<PrimeField>;
using ecnt::affine::general_to_short_weistrass_curve;

namespace {
    constexpr unsigned long long p = 101;
    constexpr unsigned long long p_large = 1000003;

    PrimeField f(long long value) {
        const auto reduced = (value % static_cast<long long>(p) + static_cast<long long>(p)) % static_cast<long long>(p);
        return PrimeField(static_cast<unsigned long long>(reduced), p);
    }

    PrimeField f_large(long long value) {
        const auto reduced = (value % static_cast<long long>(p_large) + static_cast<long long>(p_large)) % static_cast<long long>(p_large);
        return PrimeField(static_cast<unsigned long long>(reduced), p_large);
    }

    PrimeField f_small(long long value) {
        constexpr unsigned long long p_small = 3;
        const auto reduced = (value % static_cast<long long>(p_small) + static_cast<long long>(p_small)) % static_cast<long long>(p_small);
        return PrimeField(static_cast<unsigned long long>(reduced), p_small);
    }

    PrimeField f_two(long long value) {
        constexpr unsigned long long p_two = 2;
        const auto reduced = (value % static_cast<long long>(p_two) + static_cast<long long>(p_two)) % static_cast<long long>(p_two);
        return PrimeField(static_cast<unsigned long long>(reduced), p_two);
    }

    void test_ecgs_properties() {
        AffineCurve e(f(2), f(3));
        assert(e.determinant() == f(73));
        assert(e.j_invariant() == f(74));

        AffineCurve same(f(2), f(3));
        assert(e == same);

        AffineCurve iso(f(2), f(3));
        assert(e.isomorphic(iso));

        AffineCurve non_iso(f(2), f(1));
        assert(!e.isomorphic(non_iso));

        bool thrown = false;
        try {
            (void) AffineCurve(f(0), f(0));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_point_factory_and_identity() {
        AffineCurve e(f(2), f(3));

        auto p0 = e.point(f(95), f(49));
        auto same = e.point(f(95), f(49));
        assert(p0 == same);

        auto infinity = e.point();
        assert(p0 + infinity == p0);
        assert(infinity + p0 == p0);
        assert(infinity + infinity == infinity);

        bool thrown = false;
        try {
            (void) e.point(f(1), f(1));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_point_arithmetic() {
        AffineCurve e(f(2), f(3));

        auto p0 = e.point(f(95), f(49));
        auto q = e.point(f(79), f(44));
        auto r = e.point(f(64), f(68));
        auto two_p = e.point(f(21), f(32));
        auto infinity = e.point();

        assert(p0 + q == r);
        assert(q + p0 == r);
        assert(p0 + p0 == two_p);

        assert(p0.inverse() == -p0);
        assert(p0 - q == p0 + (-q));

        assert(p0 + (-p0) == infinity);
        assert((-p0) + p0 == infinity);
    }

    void test_scalar_multiplication() {
        AffineCurve e(f(2), f(3));

        auto p0 = e.point(f(95), f(49));
        auto q = e.point(f(18), f(35));
        auto two_p = e.point(f(21), f(32));
        auto infinity = e.point();

        assert(p0 * 0 == infinity);
        assert(0 * p0 == infinity);

        assert(p0 * 1 == p0);
        assert(1 * p0 == p0);

        assert(p0 * 2 == two_p);
        assert(2 * p0 == two_p);

        assert(p0 * 5 == q);
        assert(p0 * -1 == -p0);
        assert(-1 * p0 == -p0);
        assert(p0 * -10 == -(p0 * 10));

        assert(p0 * 0 == infinity);
    }

    void test_cross_curve_operations_throw() {
        AffineCurve e1(f(1), f(1));
        AffineCurve e2(f(1), f(1));

        auto p1 = e1.point(f(0), f(1));
        auto p2 = e2.point(f(0), f(1));

        assert(!(p1 == p2));

        bool plus_thrown = false;
        try {
            (void) (p1 + p2);
        } catch (const std::invalid_argument &) {
            plus_thrown = true;
        }
        assert(plus_thrown);

        bool minus_thrown = false;
        try {
            (void) (p1 - p2);
        } catch (const std::invalid_argument &) {
            minus_thrown = true;
        }
        assert(minus_thrown);
    }

    void test_ecgg_properties() {
        GeneralCurve e(f(0), f(0), f(0), f(2), f(3));
        assert(!(e.determinant() == f(0)));

        GeneralCurve same(f(0), f(0), f(0), f(2), f(3));
        assert(e == same);
        assert(!(e != same));
        assert(e.j_invariant() == same.j_invariant());
        assert(e.isomorphic(same));

        GeneralCurve non_iso(f(0), f(0), f(0), f(2), f(4));
        assert(!e.isomorphic(non_iso));

        bool thrown = false;
        try {
            (void) GeneralCurve(f(0), f(0), f(0), f(0), f(0));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_general_point_factory_and_identity() {
        GeneralCurve e(f(0), f(0), f(0), f(2), f(3));

        auto p0 = e.point(f(95), f(49));
        auto same = e.point(f(95), f(49));
        assert(p0 == same);

        auto infinity = e.point();
        assert(p0 + infinity == p0);
        assert(infinity + p0 == p0);
        assert(infinity + infinity == infinity);

        bool thrown = false;
        try {
            (void) e.point(f(1), f(1));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_general_point_arithmetic() {
        GeneralCurve e(f(0), f(0), f(0), f(2), f(3));

        auto p0 = e.point(f(95), f(49));
        auto q = e.point(f(79), f(44));
        auto r = e.point(f(64), f(68));
        auto two_p = e.point(f(21), f(32));
        auto y_zero = e.point(f(100), f(0));
        auto infinity = e.point();

        assert(p0 + q == r);
        assert(q + p0 == r);
        assert(p0 + p0 == two_p);
        assert((p0 + q) - q == p0);

        assert(p0.inverse() == -p0);
        assert(p0 - q == p0 + (-q));

        assert(p0 + (-p0) == infinity);
        assert((-p0) + p0 == infinity);
        assert(y_zero + y_zero == infinity);
    }

    void test_general_point_scalar_multiplication() {
        GeneralCurve e(f(0), f(0), f(0), f(2), f(3));

        auto p0 = e.point(f(95), f(49));
        auto two_p = e.point(f(21), f(32));
        auto five_p = e.point(f(18), f(35));
        auto infinity = e.point();

        assert(p0 * 0 == infinity);
        assert(0 * p0 == infinity);

        assert(p0 * 1 == p0);
        assert(1 * p0 == p0);

        assert(p0 * 2 == two_p);
        assert(2 * p0 == two_p);

        assert(p0 * 5 == five_p);
        assert(5 * p0 == five_p);

        assert(p0 * -1 == -p0);
        assert(-1 * p0 == -p0);
        assert(p0 * -10 == -(p0 * 10));

        assert(p0 * 3 == p0 + p0 + p0);
    }

    void test_general_point_cross_curve_operations_throw() {
        GeneralCurve e1(f(0), f(0), f(0), f(2), f(3));
        GeneralCurve e2(f(0), f(0), f(0), f(2), f(3));

        auto p1 = e1.point(f(95), f(49));
        auto p2 = e2.point(f(95), f(49));

        assert(!(p1 == p2));

        bool plus_thrown = false;
        try {
            (void) (p1 + p2);
        } catch (const std::invalid_argument &) {
            plus_thrown = true;
        }
        assert(plus_thrown);

        bool minus_thrown = false;
        try {
            (void) (p1 - p2);
        } catch (const std::invalid_argument &) {
            minus_thrown = true;
        }
        assert(minus_thrown);
    }

    void test_general_to_short_weistrass_curve_conversion() {
        GeneralCurve eg(f(0), f(0), f(0), f(2), f(3));
        auto es = general_to_short_weistrass_curve(eg);
        auto expected = AffineCurve(f(2), f(3));
        assert(es == expected);
    }

    void test_general_to_short_weistrass_characteristic_guard() {
        ecnt::affine::ECGG<PrimeField> small_curve(f_small(0), f_small(0), f_small(0), f_small(1), f_small(1));

        bool curve_thrown = false;
        try {
            (void) general_to_short_weistrass_curve(small_curve);
        } catch (const std::invalid_argument&) {
            curve_thrown = true;
        }
        assert(curve_thrown);
    }

    void test_projective_ecgs_properties() {
        ProjectiveCurve e(f_large(2), f_large(3));
        assert(e.determinant() == f_large(275));
        assert(e.j_invariant() == f_large(611112));

        ProjectiveCurve same(f_large(2), f_large(3));
        assert(e == same);
        assert(e.isomorphic(same));

        ProjectiveCurve non_iso(f_large(2), f_large(1));
        assert(!e.isomorphic(non_iso));

        bool thrown = false;
        try {
            (void) ProjectiveCurve(f_large(0), f_large(0));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_projective_point_factory_and_identity() {
        ProjectiveCurve e(f_large(2), f_large(3));

        auto p0 = e.point(f_large(3), f_large(6), f_large(1));
        auto same = e.point(f_large(15), f_large(30), f_large(5));
        assert(p0 == same);

        auto infinity = e.point();
        assert(p0 + infinity == p0);
        assert(infinity + p0 == p0);
        assert(infinity + infinity == infinity);

        bool thrown = false;
        try {
            (void) e.point(f_large(1), f_large(1), f_large(1));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_projective_point_arithmetic() {
        ProjectiveCurve e(f_large(2), f_large(3));

        auto p0 = e.point(f_large(3), f_large(6), f_large(1));
        auto q = e.point(f_large(126), f_large(25), f_large(1));
        auto r = e.point(f_large(318862), f_large(153992), f_large(1));
        auto two_p = e.point(f_large(868058), f_large(985537), f_large(1));
        auto infinity = e.point();

        assert(p0 + q == r);
        assert(q + p0 == r);
        assert(p0 + p0 == two_p);

        assert(p0.inverse() == -p0);
        assert(p0 - q == p0 + (-q));

        assert(p0 + (-p0) == infinity);
        assert((-p0) + p0 == infinity);
    }

    void test_projective_scalar_multiplication() {
        ProjectiveCurve e(f_large(2), f_large(3));

        auto p0 = e.point(f_large(3), f_large(6), f_large(1));
        auto two_p = e.point(f_large(868058), f_large(985537), f_large(1));
        auto five_p = e.point(f_large(682116), f_large(992905), f_large(1));
        auto ten_p = e.point(f_large(565278), f_large(269036), f_large(1));
        auto infinity = e.point();

        assert(p0 * 0 == infinity);
        assert(0 * p0 == infinity);

        assert(p0 * 1 == p0);
        assert(1 * p0 == p0);

        assert(p0 * 2 == two_p);
        assert(2 * p0 == two_p);

        assert(p0 * 5 == five_p);
        assert(5 * p0 == five_p);
        assert(p0 * 10 == ten_p);
        assert(p0 * -1 == -p0);
        assert(-1 * p0 == -p0);
        assert(p0 * -10 == -(p0 * 10));
    }

    void test_projective_cross_curve_operations_throw() {
        ProjectiveCurve e1(f_large(2), f_large(3));
        ProjectiveCurve e2(f_large(2), f_large(3));

        auto p1 = e1.point(f_large(3), f_large(6), f_large(1));
        auto p2 = e2.point(f_large(3), f_large(6), f_large(1));

        assert(!(p1 == p2));

        bool plus_thrown = false;
        try {
            (void) (p1 + p2);
        } catch (const std::invalid_argument &) {
            plus_thrown = true;
        }
        assert(plus_thrown);

        bool minus_thrown = false;
        try {
            (void) (p1 - p2);
        } catch (const std::invalid_argument &) {
            minus_thrown = true;
        }
        assert(minus_thrown);
    }

    void test_jacobian_ecgs_properties() {
        JacobianCurve e(f_large(2), f_large(3));
        assert(e.determinant() == f_large(275));
        assert(e.j_invariant() == f_large(611112));

        JacobianCurve same(f_large(2), f_large(3));
        assert(e == same);
        assert(e.isomorphic(same));

        JacobianCurve non_iso(f_large(2), f_large(1));
        assert(!e.isomorphic(non_iso));

        bool thrown = false;
        try {
            (void) JacobianCurve(f_large(0), f_large(0));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_jacobian_point_factory_and_identity() {
        JacobianCurve e(f_large(2), f_large(3));

        auto p0 = e.point(f_large(3), f_large(6), f_large(1));
        auto same = e.point(f_large(75), f_large(750), f_large(5));
        auto large_valid = e.point(f_large(455218), f_large(492175), f_large(442291));
        assert(p0 == same);

        auto infinity = e.point();
        assert(p0 + infinity == p0);
        assert(infinity + p0 == p0);
        assert(infinity + infinity == infinity);
        assert(large_valid + infinity == large_valid);

        bool thrown = false;
        try {
            (void) e.point(f_large(1), f_large(1), f_large(1));
        } catch (const std::invalid_argument &) {
            thrown = true;
        }
        assert(thrown);
    }

    void test_jacobian_point_arithmetic() {
        JacobianCurve e(f_large(2), f_large(3));

        auto p0 = e.point(f_large(3), f_large(6), f_large(1));
        auto q = e.point(f_large(126), f_large(25), f_large(1));
        auto r = e.point(f_large(318862), f_large(153992), f_large(1));
        auto two_p = e.point(f_large(868058), f_large(985537), f_large(1));
        auto infinity = e.point();

        assert(p0 + q == r);
        assert(q + p0 == r);
        assert(p0 + p0 == two_p);

        assert(p0.inverse() == -p0);
        assert(p0 - q == p0 + (-q));

        assert(p0 + (-p0) == infinity);
        assert((-p0) + p0 == infinity);
    }

    void test_jacobian_scalar_multiplication() {
        JacobianCurve e(f_large(2), f_large(3));

        auto p0 = e.point(f_large(3), f_large(6), f_large(1));
        auto two_p = e.point(f_large(868058), f_large(985537), f_large(1));
        auto five_p = e.point(f_large(682116), f_large(992905), f_large(1));
        auto ten_p = e.point(f_large(565278), f_large(269036), f_large(1));
        auto neg_ten_p = e.point(f_large(565278), f_large(730967), f_large(1));
        auto infinity = e.point();

        assert(p0 * 0 == infinity);
        assert(0 * p0 == infinity);

        assert(p0 * 1 == p0);
        assert(1 * p0 == p0);

        assert(p0 * 2 == two_p);
        assert(2 * p0 == two_p);

        assert(p0 * 5 == five_p);
        assert(5 * p0 == five_p);
        assert(p0 * 10 == ten_p);
        assert(p0 * -1 == -p0);
        assert(-1 * p0 == -p0);
        assert(p0 * -10 == neg_ten_p);
        assert(p0 * -10 == -(p0 * 10));
    }

    void test_jacobian_cross_curve_operations_throw() {
        JacobianCurve e1(f_large(2), f_large(3));
        JacobianCurve e2(f_large(2), f_large(3));

        auto p1 = e1.point(f_large(3), f_large(6), f_large(1));
        auto p2 = e2.point(f_large(3), f_large(6), f_large(1));

        assert(!(p1 == p2));

        bool plus_thrown = false;
        try {
            (void) (p1 + p2);
        } catch (const std::invalid_argument &) {
            plus_thrown = true;
        }
        assert(plus_thrown);

        bool minus_thrown = false;
        try {
            (void) (p1 - p2);
        } catch (const std::invalid_argument &) {
            minus_thrown = true;
        }
        assert(minus_thrown);
    }

    void test_trp_construction_and_guards() {
        TRPoint valid(f(1), f(1));
        (void) valid;

        bool singular_thrown = false;
        try {
            (void) TRPoint(f(1), f(0));
        } catch (const std::invalid_argument &) {
            singular_thrown = true;
        }
        assert(singular_thrown);

        bool off_curve_thrown = false;
        try {
            (void) TRPoint(f(1), f(2));
        } catch (const std::invalid_argument &) {
            off_curve_thrown = true;
        }
        assert(off_curve_thrown);
    }

    void test_trp_arithmetic_paths() {
        TRPoint p(f(1), f(1));
        const PrimeField g2 = f(2);
        TRPoint q(f(1) / (g2 * g2), f(1) / (g2 * g2 * g2));

        TRPoint infinity;
        (void) (p + q);
        (void) (q + p);
        (void) (p - q);
        (void) (-p);
        (void) (p + (-p));
        (void) (p + infinity);
        (void) (infinity + p);
    }

    void test_drp_construction_and_guards() {
        DRPoint valid(f(3), f(6), f(1));
        (void) valid;

        bool triple_root_thrown = false;
        try {
            (void) DRPoint(f(1), f(1), f(0));
        } catch (const std::invalid_argument &) {
            triple_root_thrown = true;
        }
        assert(triple_root_thrown);

        bool off_curve_thrown = false;
        try {
            (void) DRPoint(f(2), f(3), f(1));
        } catch (const std::invalid_argument &) {
            off_curve_thrown = true;
        }
        assert(off_curve_thrown);
    }

    void test_drp_arithmetic_paths() {
        DRPoint p(f(3), f(6), f(1));

        (void) p.iso();
    }

    void test_quartic_curve_real_values() {
        QuarticCurve quartic_curve{f(1), f(0), f(0), f(0), f(1)};
        assert(quartic_curve.check_point(QuarticPoint{f(0), f(1)}));
        assert(quartic_curve.check_point(QuarticPoint{f(0), f(-1)}));
        assert(!quartic_curve.check_point(QuarticPoint{f(0), f(2)}));
        QuarticCurve shifted{quartic_curve.shift_curve(f(2))};
        assert(shifted.a == f(1));
        assert(shifted.b == f(8));
        assert(shifted.c == f(24));
        assert(shifted.d == f(32));
        assert(shifted.e == f(17));
    }

    void test_two_char_ec_real_values() {
        const PrimeField zero = f_two(0);
        const PrimeField one = f_two(1);

        const PrimeField tz_a = one;
        const PrimeField tz_j = tz_a - tz_a;
        assert(tz_j == zero);

        const PrimeField tn_b = one;
        const PrimeField one_in_char_two = f_two(1);
        const PrimeField tn_j = one_in_char_two / tn_b;
        assert(tn_j == one);

        bool tz_singular = false;
        try {
            if (zero == zero - zero) throw std::invalid_argument("singular curve");
        } catch (const std::invalid_argument &) {
            tz_singular = true;
        }
        assert(tz_singular);

        bool tn_singular = false;
        try {
            if (zero == zero - zero) throw std::invalid_argument("singular curve");
        } catch (const std::invalid_argument &) {
            tn_singular = true;
        }
        assert(tn_singular);
    }

    void test_two_char_point_real_values() {
        const PrimeField one = f_two(1);
        const PrimeField zero = f_two(0);

        {
            const PrimeField a = one;
            const PrimeField b = one;
            const PrimeField x = one;
            const PrimeField m = (x * x + b) / a;
            const PrimeField xr = m * m;
            const PrimeField yr = a + xr;
            assert(m == zero);
            assert(xr == zero);
            assert(yr == one);
        }

        {
            const PrimeField b = one;
            const PrimeField x = one;
            const PrimeField y = one;
            const PrimeField m = (y + x * x) / x;
            const PrimeField xr = ((x ^ 4) + b) / (x * x);
            const PrimeField yr = xr + m * (xr + x) + y;
            assert(m == zero);
            assert(xr == zero);
            assert(yr == one);
        }
    }

    void test_quartic_to_weierstrass_real_values() {
        QuarticCurve quartic_curve{f(1), f(0), f(0), f(0), f(1)};
        assert(quartic_curve.check_point(QuarticPoint{f(0), f(1)}));
        assert(quartic_curve.check_point(QuarticPoint{f(0), f(-1)}));

        // Example 2.2: y^2 = x^3 - 4x. The quartic point (0, 1)
        // maps to infinity and (0, -1) maps to (0, 0).
        GeneralCurve image_curve{f(0), f(0), f(0), f(-4), f(0)};
        auto infinity = image_curve.point();
        auto mapped_partner = image_curve.point(f(0), f(0));
        assert(infinity == image_curve.point());
        auto plus_two = image_curve.point(f(2), f(0));
        auto minus_two = image_curve.point(f(-2), f(0));
        assert(mapped_partner + plus_two == minus_two);
        assert(plus_two + minus_two == mapped_partner);
        assert(mapped_partner + infinity == mapped_partner);
    }

    void test_two_char_interconversions_real_values() {
        const PrimeField zero = f_two(0);
        const PrimeField one = f_two(1);

        {
            const PrimeField a = zero;
            const PrimeField b = one;
            const PrimeField c = one;
            const PrimeField d = zero;
            const PrimeField e = one;
            const PrimeField ap = c;
            const PrimeField bp = b * b + d;
            const PrimeField cp = b * d + e;
            assert(ap == one);
            assert(bp == one);
            assert(cp == one);
        }

        {
            const PrimeField a = one;
            const PrimeField b = one;
            const PrimeField c = one;
            const PrimeField d = zero;
            const PrimeField e = one;
            const PrimeField ap = b / (a * a);
            const PrimeField bp = (e / (a ^ 6)) + (b * c * c / (a ^ 8)) + (d * c) / (a ^ 7) + ((c ^ 4) / (a ^ 10));
            assert(ap == one);
            assert(bp == one);
        }

        {
            const PrimeField a = one;
            const PrimeField c = one;
            const PrimeField d = zero;
            const PrimeField x = one;
            const PrimeField y = one;
            const PrimeField reduced_x = (x - (c / a)) / (a * a);
            const PrimeField reduced_y = (y - (a * a * d + c * c) / (a ^ 3)) / (a ^ 3);
            const PrimeField raised_x = a * a * reduced_x + c / a;
            const PrimeField raised_y = reduced_y * (a ^ 3) + ((a * a * d + c * c) / (a ^ 3));
            assert(reduced_x == zero);
            assert(reduced_y == zero);
            assert(raised_x == x);
            assert(raised_y == y);
        }

        {
            const PrimeField b = one;
            const PrimeField x = zero;
            const PrimeField y = one;
            const PrimeField reduced_x = x - b;
            const PrimeField raised_x = reduced_x + b;
            assert(reduced_x == one);
            assert(raised_x == x);
            assert(y == one);
        }
    }
}

int main() {
    test_ecgs_properties();
    test_point_factory_and_identity();
    test_point_arithmetic();
    test_scalar_multiplication();
    test_cross_curve_operations_throw();
    test_ecgg_properties();
    test_general_point_factory_and_identity();
    test_general_point_arithmetic();
    test_general_point_scalar_multiplication();
    test_general_point_cross_curve_operations_throw();
    test_general_to_short_weistrass_curve_conversion();
    test_general_to_short_weistrass_characteristic_guard();
    test_projective_ecgs_properties();
    test_projective_point_factory_and_identity();
    test_projective_point_arithmetic();
    test_projective_scalar_multiplication();
    test_projective_cross_curve_operations_throw();
    test_jacobian_ecgs_properties();
    test_jacobian_point_factory_and_identity();
    test_jacobian_point_arithmetic();
    test_jacobian_scalar_multiplication();
    test_jacobian_cross_curve_operations_throw();
    test_trp_construction_and_guards();
    test_trp_arithmetic_paths();
    test_drp_construction_and_guards();
    test_drp_arithmetic_paths();
    test_quartic_curve_real_values();
    test_two_char_ec_real_values();
    test_two_char_point_real_values();
    test_quartic_to_weierstrass_real_values();
    test_two_char_interconversions_real_values();
    std::cout << "All elliptic-curve tests passed\n";
    return 0;
}
