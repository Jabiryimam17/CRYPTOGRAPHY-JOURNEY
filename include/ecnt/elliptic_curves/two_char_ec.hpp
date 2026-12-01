#pragma once;


#include <memory>
#include <ecnt/elliptic_curves/two_char_point.hpp>
#include <ecnt/elliptic_curves/ecgg.hpp>

namespace ecnt::affine {
    template<typename F>
    class TECGG:public ECGG<F> {
        std::unique_ptr<ECGG<F>> ER;
    public:
        TECGG(F a, F b, F c, F d, F e);


    };

    template<typename F>
    class TZECG:public ECGG<F> {
        F a, b, c;
    public:
        TZECG(F a, F b, F c);

        F j_invariant() const override;
    };

    template<typename F>
    class TNECG:public ECGG<F> {
        F a, b;
    public:
        TNECG(F a, F b);

        F j_invariant() const override;
    };

    template<typename F>
    TZECG<F> gen_to_tz(const TECGG<F>& E);

    template<typename F>

}