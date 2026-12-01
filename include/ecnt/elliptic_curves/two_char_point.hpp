#pragma once

#include <ecnt/elliptic_curves/general_point.hpp>

#include <ecnt/elliptic_curves/two_char_ec.hpp>

namespace ecnt::affine {
    
    template<typename F>
    class TECGG;
    
    template<typename F>
    class TPoint:public GPoint<F> {
        F x, y;
        TECGG<F>* E;
        std::unique_ptr<GPoint<F>> PR;
    public:
        TPoint(F x, F y, TECGG<F>* E);
        
        TPoint(TECGG<F>* E);
        



        TPoint operator*(long long s) const override;

        friend TPoint operator*(long long s, const TPoint& P) {
            return P * s;
        };



        
    };

    template<typename F>
    class TZPoint:public GPoint<F> {
        F x, y;
        TZECG<F>* E;
    public:
        TZPoint(F x, F y, TZECG<F>* E);

        TZPoint(TZECG<F>* E);




        TZPoint operator*(long long e) const override;

        TZPoint doublep() const;

        friend TZPoint operator*(long long s, const TZPoint& P) {
            return P * s;
        };
    };

    template<typename F>
    class TNPoint: public GPoint<F> {
        F x, y;
        TNECG<F>* E;
    public:
        TNPoint(F x, F y, TNECG<F>* E);

        TNPoint(TNECG<F>* E);

        TNPoint operator*(long long s) const override;

        TNPoint doublep() const;

        friend TNPoint operator*(long long s, const TNPoint& P) {
            return P * s;
        };
    };
}
