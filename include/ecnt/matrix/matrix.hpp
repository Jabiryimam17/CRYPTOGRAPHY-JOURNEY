#pragma once

#include <cstddef>
#include <vector>

namespace ecnt {
    // Zero comes from passed values, never F{0}, so PrimeField stays in its own field.
    template<typename F>
    class Matrix {
    public:
        static constexpr std::size_t default_cutoff = 32;

        Matrix(std::size_t rows, std::size_t cols, const F &fill);
        explicit Matrix(const std::vector<std::vector<F>> &rows);
        static Matrix identity(std::size_t n, const F &_1);

        std::size_t rows() const { return n_rows; }
        std::size_t cols() const { return n_cols; }
        F &operator()(std::size_t i, std::size_t j) { return data[i * n_cols + j]; }
        const F &operator()(std::size_t i, std::size_t j) const { return data[i * n_cols + j]; }
        std::vector<F> row(std::size_t i) const;

        bool operator==(const Matrix &rhs) const;
        Matrix operator+(const Matrix &rhs) const;
        Matrix operator-(const Matrix &rhs) const;
        Matrix operator*(const F &s) const;
        Matrix operator*(const Matrix &rhs) const;

        Matrix multiply_naive(const Matrix &rhs) const;
        Matrix multiply_strassen(const Matrix &rhs, std::size_t cutoff = default_cutoff) const;
        Matrix multiply_blocked(const Matrix &rhs, std::size_t width,
                                std::size_t cutoff = default_cutoff) const;

        Matrix block(std::size_t r, std::size_t c, std::size_t nr, std::size_t nc) const; // zero outside bounds
        void set_block(std::size_t r, std::size_t c, const Matrix &b);                    // clipped to fit

    private:
        static Matrix winograd(const Matrix &L, const Matrix &R, std::size_t cutoff);

        std::size_t n_rows, n_cols;
        F _0;
        std::vector<F> data;
    };
}
