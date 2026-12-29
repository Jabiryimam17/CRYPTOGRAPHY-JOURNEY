#include <cmath>
#include <ecnt/polynomials/polynomialmod.hpp>
#include <ecnt/matrix/matrix.hpp>
#include <stdexcept>
#include <ecnt/fields/prime_field.hpp>
#include <ecnt/polynomials/algorithms.hpp>
#include <cstdlib>

namespace ecnt {
    template<typename F>
    PolynomialMod<F>::PolynomialMod(Polynomial<F> value, Polynomial<F> modulus):value(value), modulus(modulus) {
        if (modulus.degree() == 0 && modulus.coefficients[0] == modulus.coefficients[0] - modulus.coefficients[0]) throw std::domain_error("Zero Polynomial Mod");
        this->value = this->value % this->modulus;
    }

    template<typename F>
    PolynomialMod<F>::PolynomialMod(size_t n, Polynomial<F> modulus):value(std::vector<F>(n + 1, modulus.coefficients[0] - modulus.coefficients[0])), modulus(modulus) {
        if (modulus.degree() == 0 && modulus.coefficients[0] == modulus.coefficients[0] - modulus.coefficients[0]) throw std::domain_error("Zero Polynomial Mod");
    }

    template<typename F>
    PolynomialMod<F>::PolynomialMod(F c, Polynomial<F> modulus):value(c), modulus(modulus) {
        if (modulus.degree() == 0 && modulus.coefficients[0] == modulus.coefficients[0] - modulus.coefficients[0]) throw std::domain_error("Zero Polynomial Mod");
        this->value = this->value % this->modulus;
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator+(const PolynomialMod& rhs) const {
        return {(this->value + rhs.value) % this->modulus, this->modulus};
    }

    template<typename F>
    size_t PolynomialMod<F>::degree() const {
        return value.degree();
    }

    template<typename F>
    F PolynomialMod<F>::evaluate(F x) const {
        F res{x - x};

        for (size_t i{degree() + 1}; i-- > 0;) res = res * x + value[i];

        return res;
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator-(const PolynomialMod& rhs) const {
        return {(this->value - rhs.value) % this->modulus, this->modulus};
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator*(const PolynomialMod& rhs) const {
        return {this->value * rhs.value % this->modulus, this->modulus};
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator*(const F s) const {
        return {value * s, modulus};
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator/(const PolynomialMod& rhs) const {
        return *this * rhs.inverse();
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator^(long long e) const {
        if (e < 0) throw std::domain_error("Negative Exponent Not Allowed");

        PolynomialMod<F> base(*this);
        PolynomialMod<F> result(algorithms::lift_scalar(1, modulus.coefficients[0] - modulus.coefficients[0]), this->modulus);

        while (e) {
            if (e & 1) result = result * base;
            base = base * base;
            e >>= 1;
        }

        return result;
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::inverse() const {
        auto res{algorithms::extended_gcd(this->value, this->modulus)};
        const F lead{res.g.coefficients[0]};
        if (res.g.degree() != 0 || lead == lead - lead) throw std::domain_error("Inverse not Found");
        const F scale{algorithms::lift_scalar(1, lead) / lead};
        if (!(lead * scale == algorithms::lift_scalar(1, lead)))
            throw std::domain_error("Inverse not Found");
        return {res.u * scale, this->modulus};
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator()(const PolynomialMod &rhs) const {
        const size_t n{modulus.degree()};
        if (n == 0) return *this;
        const size_t m{static_cast<size_t>(std::sqrt(n - 1)) + 1};
        const F _0{modulus[0] - modulus[0]};
        Matrix<F> B(m, m, _0);
        for (size_t i{0}; i < n; i++) B(i / m, i % m) = value[i];

        Matrix<F> A(m, n, _0);
        PolynomialMod<F> power{algorithms::lift_scalar(1, _0), modulus};
        for (size_t i{0}; i < m; i++) {
            const Polynomial<F> &C{power.value};
            for (size_t j{0}; j < n; j++) A(i, j) = C[j];
            power = power * rhs;
        }

        const Matrix<F> R{B.multiply_blocked(A, m)};
        std::vector<PolynomialMod<F>> coeffs;
        coeffs.reserve(m);
        for (size_t i{0}; i < m; i++) coeffs.emplace_back(Polynomial<F>(R.row(i)), modulus);
        Polynomial<PolynomialMod<F>> BP(std::move(coeffs));
        return BP.evaluate(power);
    }


    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::fast_composition(unsigned long long n) const {
        const F _0{modulus[0] - modulus[0]};
        const F _1{algorithms::lift_scalar(1, _0)};
        PolynomialMod<F> R{Polynomial<F>(std::vector<F>{_0, _1}), modulus};
        PolynomialMod<F> B{*this};
        while (n) {
            if (n & 1) R = R(B);
            n >>= 1;
            if (n) B = B(B);
        }
        return R;
    }

    template<typename F>
    bool PolynomialMod<F>::operator==(const PolynomialMod &rhs) const {
        return this->modulus == rhs.modulus && this->value % rhs.modulus == rhs.value % rhs.modulus;
    }

    template class PolynomialMod<int>;
    template class PolynomialMod<ecnt::fields::PrimeField>;
}