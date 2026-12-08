#include <cmath>
#include <ecnt/polynomials/polynomialmod.hpp>
#include <stdexcept>
#include <ecnt/fields/prime_field.hpp>
#include <ecnt/polynomials/algorithms.hpp>
#include <cstdlib>

namespace ecnt {
    template<typename F>
    PolynomialMod<F>::PolynomialMod(Polynomial<F> value, Polynomial<F> modulus):value(value), modulus(modulus) {
        if (modulus == Polynomial<F>(F{0})) throw std::domain_error("Zero Polynomial Mod");
        this->value = this->value % this->modulus;
    }

    template<typename F>
    PolynomialMod<F>::PolynomialMod(size_t n, Polynomial<F> modulus):value(n), modulus(modulus) {
        if (modulus == Polynomial<F>(F{0})) throw std::domain_error("Zero Polynomial Mod");
    }

    template<typename F>
    PolynomialMod<F>::PolynomialMod(F c, Polynomial<F> modulus):value(c), modulus(modulus) {
        if (modulus == Polynomial<F>(F{0})) throw std::domain_error("Zero Polynomial Mod");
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
        F res{F{0}};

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
        auto res{algorithms::extended_gcd(rhs.value, rhs.modulus)};
        if (res.g != Polynomial(F{1})) throw std::domain_error("Inverse not Found");
        return {res.u * this->value, this->modulus};
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator^(long long e) const {
        if (e < 0) throw std::domain_error("Negative Exponent Not Allowed");

        PolynomialMod<F> base(*this);
        PolynomialMod<F> result(F{1}, this->modulus);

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
        if (res.g != Polynomial(F{1})) throw std::domain_error("Inverse not Found");
        return {res.u, this->modulus};
    }

    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::operator()(const PolynomialMod &rhs) const {
        // assert(modulus==rhs.modulus);
        size_t n{modulus.degree()};
        size_t m= std::sqrt(n-1)+1;
        Matrix<F> B(m, std::vector<F>(m, F{0}));
        for (size_t i{0}; i < n; i++) B[i/m][i%m] = (*this).value[i];
        Matrix<F> A(m, std::vector<F>(n, F{0}));
        PolynomialMod<F> HP{{F{1}}, this->modulus};
        for (size_t i{0}; i < m; i++) {
            A[i]=HP.value.coefficients;
            HP=HP*rhs;
        }
        Matrix<F> R{algorithms::mul_blocked(B, A, m)};
        PolynomialMod<PolynomialMod<F>> BP(m-1, this->modulus);
        for (size_t i{0}; i < m; i++) BP[i]=R[i];
        PolynomialMod<F> FR(BP.evaluate(HP));
        return FR;
    }


    template<typename F>
    PolynomialMod<F> PolynomialMod<F>::fast_composition(unsigned long long n) const {
        auto B{(*this)};
        F _1{algorithms::lift_scalar(1, B[0])};
        PolynomialMod<F> R{{_1-_1, _1}};
        while (n) {
            if (n&1) R=R(B);
            n>>=1;
            if (n) B=B(B);
        }
        return R;

    };

    template<typename F>
    bool PolynomialMod<F>::operator==(const PolynomialMod &rhs) const {
        return this->modulus == rhs.modulus && this->value % rhs.modulus == rhs.value % rhs.modulus;
    }

    template class PolynomialMod<int>;
    template class PolynomialMod<ecnt::fields::PrimeField>;
}