#include <algorithm>
#include <ecnt/fields/prime_field.hpp>
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/polynomials/polynomial.hpp>
#include <stdexcept>

namespace ecnt {
    template<typename F>
    Polynomial<F>::Polynomial(size_t n) : coefficients(n + 1, F{0}) {
    };

    template<typename F>
    Polynomial<F>::Polynomial(F c) : coefficients{c} {
    }

    template<typename F>
    bool Polynomial<F>::operator==(const Polynomial &rhs) const {
        size_t pn{degree()}, qn{rhs.degree()};
        if (pn != qn) return false;
        for (size_t i{0}; i <= qn; i++) {
            if ((*this)[i] != rhs[i]) return false;
        }
        return true;
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::operator+(const Polynomial &rhs) const {
        auto pn{degree()}, qn{rhs.degree()};
        size_t rn{std::max(qn, pn)};
        const F _0{coefficients[0] - coefficients[0]};
        Polynomial<F> R(std::vector<F>(rn + 1, _0));
        for (size_t i{0}; i <= rn; i++) {
            R[i] = (i <= pn ? (*this)[i] : _0) + (i <= qn ? rhs[i] : _0);
        }
        return R;
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::operator-(const Polynomial &rhs) const {
        auto pn{degree()}, qn{rhs.degree()};
        size_t rn{std::max(pn, qn)};
        const F _0{coefficients[0] - coefficients[0]};
        Polynomial<F> R(std::vector<F>(rn + 1, _0));
        for (size_t i{0}; i <= rn; i++) {
            R[i] = (i <= pn ? (*this)[i] : _0) - (i <= qn ? rhs[i] : _0);
        }
        return R;
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::operator*(const Polynomial &rhs) const {
        auto pn{degree()}, qn{rhs.degree()};
        size_t rn{qn + pn};
        Polynomial<F> R(std::vector<F>(rn + 1, coefficients[0] - coefficients[0]));
        for (size_t i{0}; i <= pn; i++) {
            for (size_t j{0}; j <= qn; j++) R[i + j] = R[i + j] + (*this)[i] * rhs[j];
        }
        return R;
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::operator*(F s) const {
        size_t pn{degree()};

        Polynomial<F> R(*this);

        for (size_t i{0}; i <= pn; i++) R[i] = (*this)[i] * s;

        return R;
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::operator/(const Polynomial &rhs) const {
        size_t pn{degree()}, dn{rhs.degree()};
        const F _0{coefficients[0] - coefficients[0]};
        if (dn == 0 && rhs[0] == _0) throw std::domain_error("Polynomial division by zero");
        size_t qn{pn >= dn ? pn - dn : 0};
        Polynomial R(*this), Q(std::vector<F>(qn + 1, _0));
        F inv_lead_d(algorithms::lift_scalar(1, _0) / rhs[dn]);
        for (size_t i{pn + 1}; i-- > dn;) {
            if (R[i] == _0) continue;
            Q[i - dn] = R[i] * inv_lead_d;
            F mul{-Q[i - dn]};
            for (size_t j{0}; j <= dn; j++) R[j + i - dn] = R[j + i - dn] + mul * rhs[j];
        }
        return Q;
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::operator%(const Polynomial &rhs) const {
        size_t pn{degree()}, dn{rhs.degree()};
        const F _0{coefficients[0] - coefficients[0]};
        if (dn == 0 && rhs[0] == _0) throw std::domain_error("Polynomial division by zero polynomial");
        Polynomial R(*this);
        F inv_lead_d(algorithms::lift_scalar(1, _0) / rhs[dn]);
        for (size_t i{pn + 1}; i-- > dn;) {
            if (R[i] == _0) continue;
            F mul{-(R[i] * inv_lead_d)};
            for (size_t j{0}; j <= dn; j++) R[j + i - dn] = R[j + i - dn] + mul * rhs[j];
        }
        if (dn == 0) {
            R[0] = _0;
        }
        return R;
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::operator^(long long e) const {
        if (e < 0) throw std::domain_error("Negative Exponent Not Allowed");
        return algorithms::power(*this, e);
    }

    template<typename F>
    Polynomial<F> Polynomial<F>::dx() const {
        size_t n{degree()};
        if (n == 0) {
            return Polynomial<F>(coefficients[0] - coefficients[0]);
        }

        Polynomial<F> Q(n - 1);
        for (size_t i{1}; i <= n; i++) {
            Q[i - 1] = coefficients[i] * algorithms::lift_scalar(static_cast<long long>(i), coefficients[i]);
        }
        return Q;
    }

    template<typename F>
    F &Polynomial<F>::operator[](size_t i) {
        return coefficients[i];
    }

    template class Polynomial<int>;
    template class Polynomial<ecnt::fields::PrimeField>;
}
