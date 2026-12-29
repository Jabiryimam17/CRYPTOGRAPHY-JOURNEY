#include <algorithm>
#include <array>
#include <stdexcept>

#include <ecnt/fields/prime_field.hpp>
#include <ecnt/matrix/matrix.hpp>

namespace ecnt {
    namespace {
        void require(bool ok, const char *message) {
            if (!ok) throw std::invalid_argument(message);
        }

        template<typename F>
        const F &first_entry(const std::vector<std::vector<F>> &rows) {
            require(!rows.empty() && !rows.front().empty(), "Matrix needs at least one entry");
            return rows.front().front();
        }
    }

    template<typename F>
    Matrix<F>::Matrix(std::size_t rows, std::size_t cols, const F &fill)
        : n_rows(rows), n_cols(cols), _0(fill - fill), data(rows * cols, fill) {}

    template<typename F>
    Matrix<F>::Matrix(const std::vector<std::vector<F>> &rows)
        : n_rows(rows.size()), n_cols(rows.empty() ? 0 : rows.front().size()),
          _0(first_entry(rows) - first_entry(rows)) {
        data.reserve(n_rows * n_cols);
        for (const auto &r : rows) {
            require(r.size() == n_cols, "Matrix rows differ in length");
            data.insert(data.end(), r.begin(), r.end());
        }
    }

    template<typename F>
    Matrix<F> Matrix<F>::identity(std::size_t n, const F &_1) {
        Matrix result(n, n, _1 - _1);
        for (std::size_t i{0}; i < n; i++) result(i, i) = _1;
        return result;
    }

    template<typename F>
    std::vector<F> Matrix<F>::row(std::size_t i) const {
        return {data.begin() + i * n_cols, data.begin() + (i + 1) * n_cols};
    }

    template<typename F>
    bool Matrix<F>::operator==(const Matrix &rhs) const {
        return n_rows == rhs.n_rows && n_cols == rhs.n_cols && data == rhs.data;
    }

    template<typename F>
    Matrix<F> Matrix<F>::operator+(const Matrix &rhs) const {
        require(n_rows == rhs.n_rows && n_cols == rhs.n_cols, "Matrix shapes differ");
        Matrix result{*this};
        for (std::size_t k{0}; k < data.size(); k++) result.data[k] = data[k] + rhs.data[k];
        return result;
    }

    template<typename F>
    Matrix<F> Matrix<F>::operator-(const Matrix &rhs) const {
        require(n_rows == rhs.n_rows && n_cols == rhs.n_cols, "Matrix shapes differ");
        Matrix result{*this};
        for (std::size_t k{0}; k < data.size(); k++) result.data[k] = data[k] - rhs.data[k];
        return result;
    }

    template<typename F>
    Matrix<F> Matrix<F>::operator*(const F &s) const {
        Matrix result{*this};
        for (std::size_t k{0}; k < data.size(); k++) result.data[k] = data[k] * s;
        return result;
    }

    template<typename F>
    Matrix<F> Matrix<F>::operator*(const Matrix &rhs) const {
        const std::size_t smallest{std::min({n_rows, n_cols, rhs.n_cols})};
        if (smallest <= default_cutoff || n_rows > 2 * n_cols) return multiply_naive(rhs);
        return multiply_blocked(rhs, n_cols);
    }

    template<typename F>
    Matrix<F> Matrix<F>::multiply_naive(const Matrix &rhs) const {
        require(n_cols == rhs.n_rows, "Matrix shapes do not allow multiplication");
        Matrix result(n_rows, rhs.n_cols, _0);
        for (std::size_t i{0}; i < n_rows; i++) {
            for (std::size_t k{0}; k < n_cols; k++) {
                const F &left{(*this)(i, k)};
                for (std::size_t j{0}; j < rhs.n_cols; j++) result(i, j) = result(i, j) + left * rhs(k, j);
            }
        }
        return result;
    }

    template<typename F>
    Matrix<F> Matrix<F>::multiply_strassen(const Matrix &rhs, std::size_t cutoff) const {
        require(n_cols == rhs.n_rows, "Matrix shapes do not allow multiplication");
        const std::size_t limit{std::max<std::size_t>(cutoff, 1)};
        const std::size_t largest{std::max({n_rows, n_cols, rhs.n_cols})};
        if (largest <= limit) return multiply_naive(rhs);

        std::size_t base{largest}, levels{0};
        while (base > limit) {
            base = (base + 1) / 2;
            levels++;
        }
        const std::size_t n{base << levels};
        return winograd(block(0, 0, n, n), rhs.block(0, 0, n, n), limit).block(0, 0, n_rows, rhs.n_cols);
    }

    template<typename F>
    Matrix<F> Matrix<F>::winograd(const Matrix &L, const Matrix &R, std::size_t cutoff) {
        const std::size_t n{L.n_rows};
        if (n <= cutoff) return L.multiply_naive(R);
        const std::size_t h{n / 2};

        const std::array<std::array<Matrix, 4>, 2> quarters{{
            {L.block(0, 0, h, h), L.block(0, h, h, h), L.block(h, 0, h, h), L.block(h, h, h, h)},
            {R.block(0, 0, h, h), R.block(0, h, h, h), R.block(h, 0, h, h), R.block(h, h, h, h)}
        }};

        const Matrix SA{quarters[0][2] + quarters[0][3]}, TA{quarters[1][1] - quarters[1][0]};
        const Matrix SB{SA - quarters[0][0]}, TB{quarters[1][3] - TA};
        const Matrix SC{quarters[0][0] - quarters[0][2]}, TC{quarters[1][3] - quarters[1][1]};
        const Matrix SD{quarters[0][1] - SB}, TD{TB - quarters[1][2]};

        const Matrix PA{winograd(quarters[0][0], quarters[1][0], cutoff)};
        const Matrix PB{winograd(quarters[0][1], quarters[1][2], cutoff)};
        const Matrix PC{winograd(SD, quarters[1][3], cutoff)};
        const Matrix PD{winograd(quarters[0][3], TD, cutoff)};
        const Matrix PE{winograd(SA, TA, cutoff)};
        const Matrix PF{winograd(SB, TB, cutoff)};
        const Matrix PG{winograd(SC, TC, cutoff)};

        const Matrix UA{PA + PB}, UB{PA + PF};
        const Matrix UC{UB + PG}, UD{UB + PE};
        const Matrix UE{UD + PC}, UF{UC - PD};
        const Matrix UG{UC + PE};

        Matrix RES(n, n, L._0);
        RES.set_block(0, 0, UA);
        RES.set_block(0, h, UE);
        RES.set_block(h, 0, UF);
        RES.set_block(h, h, UG);
        return RES;
    }

    template<typename F>
    Matrix<F> Matrix<F>::multiply_blocked(const Matrix &rhs, std::size_t width, std::size_t cutoff) const {
        require(n_cols == rhs.n_rows, "Matrix shapes do not allow multiplication");
        require(width > 0, "Block width must be positive");
        Matrix result(n_rows, rhs.n_cols, _0);
        for (std::size_t start{0}; start < rhs.n_cols; start += width) {
            const std::size_t w{std::min(width, rhs.n_cols - start)};
            result.set_block(0, start, multiply_strassen(rhs.block(0, start, rhs.n_rows, w), cutoff));
        }
        return result;
    }

    template<typename F>
    Matrix<F> Matrix<F>::block(std::size_t r, std::size_t c, std::size_t nr, std::size_t nc) const {
        Matrix result(nr, nc, _0);
        for (std::size_t i{0}; i < nr && r + i < n_rows; i++) {
            for (std::size_t j{0}; j < nc && c + j < n_cols; j++) result(i, j) = (*this)(r + i, c + j);
        }
        return result;
    }

    template<typename F>
    void Matrix<F>::set_block(std::size_t r, std::size_t c, const Matrix &b) {
        for (std::size_t i{0}; i < b.n_rows && r + i < n_rows; i++) {
            for (std::size_t j{0}; j < b.n_cols && c + j < n_cols; j++) (*this)(r + i, c + j) = b(i, j);
        }
    }

    template class Matrix<int>;
    template class Matrix<ecnt::fields::PrimeField>;
}
