#pragma once

#include <memory>
#include <ecnt/elliptic_curves/ecgg.hpp>

namespace ecnt::affine {
    template<typename F>
    class TZECG : public ECGG<F> {
    public:
        TZECG(F c, F d, F e);

        F j_invariant() const override;
    };

    template<typename F>
    class TNECG : public ECGG<F> {
    public:
        TNECG(F b, F e);

        F j_invariant() const override;
    };

    template<typename F>
    class TECGG : public ECGG<F> {
        std::shared_ptr<ECGG<F>> ER;
    public:
        TECGG(F a, F b, F c, F d, F e);

        bool ordinary() const;

        ECGG<F>* reduced() const;
    };
}
