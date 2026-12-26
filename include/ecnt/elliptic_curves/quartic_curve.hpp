#pragma once

// #include <ecnt/elliptic_curves/elliptic_curve.hpp>
namespace ecnt::affine {

    template<typename F>
    class QPoint {
    public:
        F x, y;
        QPoint(F x, F y);
    };

    template<typename F>
    class QuarticCurve {
    public:
        F a, b, c, d, e;

        QuarticCurve(F a, F b, F c, F d, F e);

        bool check_point(const QPoint<F>& P) const;

        QuarticCurve shift_curve(F p) const;
    };
}
