#pragma once
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace ecnt {
    template<typename F>
    class Polynomial {
    public:
        std::vector<F> coefficients;

        Polynomial() : coefficients(1, F{}) {}

        explicit Polynomial(size_t n);

        explicit Polynomial(std::vector<F> coefs);

        explicit Polynomial(F c);

        size_t degree() const;

        F evaluate(F x) const;

        bool operator==(const Polynomial &rhs) const;

        Polynomial operator+(const Polynomial &rhs) const;

        Polynomial operator-(const Polynomial &rhs) const;

        Polynomial operator*(const Polynomial &rhs) const;

        Polynomial operator*(F s) const;

        Polynomial operator/(const Polynomial &rhs) const;

        Polynomial operator%(const Polynomial &rhs) const;

        Polynomial operator^(long long e) const;

        Polynomial dx() const;

        F operator[](size_t i) const;

        F &operator[](size_t i);
    };

    template<typename F>
    Polynomial<F>::Polynomial(std::vector<F> coef) : coefficients(std::move(coef)) {
        if constexpr (std::is_constructible_v<F, int>) {
            if (coefficients.empty()) coefficients.push_back(F{0});
        } else {
            if (coefficients.empty()) throw std::invalid_argument("Polynomial coefficients must be non-empty");
        }
    }

    template<typename F>
    size_t Polynomial<F>::degree() const {
        size_t n{coefficients.size() - 1};
        while (n > 0 && coefficients[n] == coefficients[n] - coefficients[n]) n--;
        return n;
    }

    template<typename F>
    F Polynomial<F>::operator[](size_t i) const {
        size_t n{degree()};
        return i <= n ? coefficients[i] : coefficients[0] - coefficients[0];
    }

    template<typename F>
    F Polynomial<F>::evaluate(F x) const {
        F res{x - x};

        for (size_t i = degree() + 1; i-- > 0;)
            res = res * x + (*this)[i];

        return res;
    }

}
