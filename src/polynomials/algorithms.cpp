#include <cassert>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <cstdlib>
#include <random>
#include <type_traits>
#include <ecnt/polynomials/algorithms.hpp>
#include <ecnt/polynomials/polynomial.hpp>
#include <ecnt/polynomials/polynomialmod.hpp>
#include <ecnt/fields/prime_field.hpp>
std::mt19937_64 rng(std::chrono::steady_clock::now().time_since_epoch().count());

namespace ecnt::algorithms {
    namespace detail {
        template<typename T>
        struct RingTraits {
            static T zero(const T &ref) { return ref - ref; }
            static T one(const T &ref) { return lift_scalar(1, ref); }
        };

        template<typename F>
        struct RingTraits<ecnt::Polynomial<F>> {
            static ecnt::Polynomial<F> zero(const ecnt::Polynomial<F> &ref) {
                const F c = ref.coefficients.empty() ? F{0} : ref.coefficients[0];
                return ecnt::Polynomial<F>(c - c);
            }
            static ecnt::Polynomial<F> one(const ecnt::Polynomial<F> &ref) {
                const F c = ref.coefficients.empty() ? F{0} : ref.coefficients[0];
                return ecnt::Polynomial<F>(lift_scalar(1, c));
            }
        };
    }

    template<typename I>
    ExtendedGcdResult<I> extended_gcd(I a, I b) {
        const I zero{detail::RingTraits<I>::zero(a)};
        const I one{detail::RingTraits<I>::one(a)};
        I up{zero}, upp{one};
        I vp{one}, vpp{zero};
        while (b != zero) {
            I q{a / b}, r{a % b};
            I un{upp - q * up}, vn{vpp - q * vp};
            a = b;
            b = r;
            upp = up, vpp = vp;
            up = un, vp = vn;
        }
        return {a, upp, vpp};
    }

    template<typename I>
    I gcd(I a, I b) {
        while (b != I{0}) {
            I q{a / b}, r{a % b};
            a = b;
            b = r;
        }
        return a;
    }


    template<typename G>
    G power(G b, long long e) {
        if (e < 0) {
            throw std::domain_error("Negative exponent is not supported for this type");
            e = -e;
        }

        G r{detail::RingTraits<G>::one(b)};

        while (e) {
            if (e & 1) r = r * b;
            b = b * b;
            e >>= 1;
        }

        return r;
    }

    template<typename G>
    G modular_inverse(const G &a, const G &mod) {
        auto result{extended_gcd(a, mod)};

        if (result.g != G{1})
            throw std::domain_error("Inverse not found");

        return result.u % mod;
    }

    template<typename G>
    G CRT(std::vector<G> values, std::vector<G> modules) {
        if (values.size() != modules.size()) throw std::invalid_argument("Size mismatch");
        size_t n{values.size()};
        G M{1};
        for (auto& m:modules) {
            auto g{gcd(M, m)};
            if (g!=G{1}) throw std::domain_error("Not Pairwise Prime");
            M=M*m;
        }

        G x{0};

        for (size_t i = 0; i < n; i++) {
            G Mi {M / modules[i]};

            G inv { modular_inverse(Mi, modules[i])};

            x = x + values[i] * Mi * inv;
        }
        return x;
    }

    template<typename F>
    F lift_scalar(long long n, const F &reference) {
        const bool is_negative = n < 0;
        unsigned long long k = static_cast<unsigned long long>(std::llabs(n));

        const F zero = reference - reference;
        F one = zero;

        if constexpr (std::is_same_v<F, ecnt::fields::PrimeField>) {
            one = ecnt::fields::PrimeField(1, reference.characterstic);
        } else {
            one = zero + F{1};
        }

        F result = zero;
        F base = one;

        while (k) {
            if (k & 1ULL) result = result + base;
            base = base + base;
            k >>= 1ULL;
        }

        return is_negative ? -result : result;
    }

    template<typename I>
    Matrix<I> mul_matrix(Matrix<I>& L, Matrix<I>& R) {
        size_t n{L.size()}, m{L.front().size()};
        assert(m==R.size());
        size_t p{R.front().size()};
        size_t N{1}, bound{std::max(std::max(n, p), m)};
        while (N < bound) N<<=1;
        auto A{pad_mat(L, N)}, B{pad_mat(R, N)};
        Matrix<I> Z{strassen_square(A, B)};
        Matrix<I> RES(n, std::vector<I>(p));
        for (size_t i{0}; i < n; i++) {
            for (size_t j{0}; j < p; j++) RES[i][j]=Z[i][j];
        }
        return RES;
    }

    template<typename I>
    Matrix<I> strassen_square(Matrix<I>& L, Matrix<I>& R) {
        size_t n{L.size()};
        if (n==1) return Matrix<I>(1, std::vector<I>(1, L[0][0]*R[0][0]));
        std::vector<std::vector<Matrix<I>>> quarters(2, std::vector<Matrix<I>>(4));
        for (size_t i{0}; i < 4; i++) quarters[0][i]=cut_mat(L, i/2*n/2, i%2*n/2, n/2, n/2);
        for (size_t i{0}; i < 4; i++) quarters[1][i]=cut_mat(R, i/2*n/2, i%2*n/2, n/2, n/2);
        Matrix<I> SA{add_mat(quarters[0][2], quarters[0][3])}, TA{sub_mat(quarters[1][1],quarters[1][0])};
        Matrix<I> SB{sub_mat(SA,quarters[0][0])}, TB{sub_mat(quarters[1][3], TA)};
        Matrix<I> SC{sub_mat(quarters[0][0],quarters[0][2])}, TC{sub_mat(quarters[1][3], quarters[1][1])};
        Matrix<I> SD{sub_mat(quarters[0][1],SB)}, TD{sub_mat(TB,quarters[1][2])};


        Matrix<I> PA{strassen_square(quarters[0][0], quarters[1][0])};
        Matrix<I> PB{strassen_square(quarters[0][1], quarters[1][2])};
        Matrix<I> PC{strassen_square(SD, quarters[1][3])};
        Matrix<I> PD{strassen_square(quarters[0][3],TD)};
        Matrix<I> PE{strassen_square(SA,TA)};
        Matrix<I> PF{strassen_square(SB, TB)};
        Matrix<I> PG{strassen_square(SC,TC)};


        Matrix<I> UA{add_mat(PA, PB)}, UB{add_mat(PA, PF)};
        Matrix<I> UC{add_mat(UB,PG)},UD{add_mat(UB, PE)};
        Matrix<I> UE{add_mat(UD, PC)},UF{sub_mat(UC, PD)};
        Matrix<I> UG{add_mat(UC, PE)};

        return join_quarters({UA, UE, UF, UG}, n);

    }

    template<typename I>
    Matrix<I> mul_blocked(Matrix<I>& L, Matrix<I>& R, size_t m) {
        size_t n{L.size()}, em{L.front().size()},p{R.size()}, q{R.front().size()};
        assert(em==p);
        Matrix<I> RES(n,std::vector<I>(q,I{0}));
        for (size_t start{0}; start < q; start+=m) {
            size_t  w{std::min(m,q-start)};
            Matrix<I> block{cut_mat(R,0,start,p,w)};
            Matrix<I> pro_block{mul_matrix(L, block)};

            for (size_t i{0}; i < n; i++) {
                for (size_t j{0}; j < w; j++)
                    RES[i][start+j] = pro_block[i][j];
            }
        }
        return RES;
    }


    template<typename I>
    Matrix<I> pad_mat(Matrix<I>& mat, size_t  N) {
        Matrix<I> nmat(N,std::vector<I>(N,I{0}));
        for (size_t i{0}; i < mat.size(); i++) {
            for (size_t j{0}; j < mat[i].size(); j++) nmat[i][j]=mat[i][j];
        }

        return nmat;
    }

    template<typename I>
    static Matrix<I> cut_mat(Matrix<I>& mat, size_t si, size_t sj, size_t NR, size_t NC) {
        Matrix<I> nmat(NR,std::vector<I>(NC, I{0}));
        for (size_t i{0}; i < NR; i++) {
            for (size_t j{0}; j < NC; j++) nmat[i][j]=mat[si+i][sj+j];
        }
        return nmat;
    }

    template<typename I>
    static Matrix<I> join_quarters(std::vector<Matrix<I>> AD, size_t N) {
        Matrix<I> nmat(N,std::vector<I>(N), I{0});
        size_t NN{N/2};
        for (size_t i{0}; i < N; i++) {
            size_t id{i/NN};
            for (size_t j{0}; j < N; j++) {
                size_t jd{j/NN};
                nmat[i][j]=AD[id*2+jd][i%NN][j%NN];
            }
        }
        return nmat;
    }
    template<typename I>
    Matrix<I> add_mat(Matrix<I>& L, Matrix<I>& R) {
        size_t n{L.size()}, m{L.front().size()};
        assert(n==R.size()&&m==R.front().size());
        Matrix<I> RES(n,std::vector<I>(m));
        for (size_t i{0}; i < n; i++) {
            for (size_t j{0}; j < m; j++) RES[i][j]=L[i][j]+R[i][j];
        }
        return RES;
    }

    template<typename I>
    Matrix<I> sub_mat(Matrix<I>& L, Matrix<I>& R) {
        size_t n{L.size()}, m{L.front().size()};
        assert(n==R.size()&&m==R.front().size());
        Matrix<I> RES(n,std::vector<I>(m));
        for (size_t i{0}; i < n; i++) {
            for (size_t j{0}; j < m; j++) RES[i][j]=L[i][j]-R[i][j];
        }
        return RES;
    }

    std::vector<ull> prime_divisors(ull num) {
        ull m= std::sqrt(num)+1;
        std::vector<ull> res;
        for (ull p{2}; p <= m; p++) {
            if (num%p==0) res.push_back(p);
            while (num%p==0) num/=p;
        }
        if (num!=1) res.push_back(num);
        return res;
    }

    bool is_prime_small(long long n);


    ull random_ull(ull l, ull r) {
        return std::uniform_int_distribution<ull>(l, r)(rng);
    }

    template<typename G>
    ull find_order(const G& g, ull group_order) {
        ull candidate{group_order};
        for (ull p{2}; p*p < candidate; p++) {
            bool in{true};
            while (group_order%p==0) {
                if (in&&g.pow(candidate/p)==G{1}) candidate/=p;
                else in=false;
                group_order/=p;
            }
        }
        return candidate;
    };

    template<typename F>
    bool quadratic_residue(const F& a) {
        return a.pow(a.order_g()-1)/2==F{1};
    }

    template<typename F>
    bool quadratic_residue(const F& a, ull N) {
        return a.pow(N-1)/2==F{1};
    }
    template<typename F>
    F tonelli_shanks(const F& a, ull N) {
        if (a==F{0}) return F{0};
        ull q{N}, m{0};
        while (q%2==0) q/=2, m++;
        if (m==0) return a.pow(N/2-1);

        assert(quadratic_residue(a));

        F z{a.rand()};
        while (quadratic_residue(z)) z=a.rand();

        F c{z.pow(q)};
        F x{a.pow((q+1)/2)}, t{a.pow(q)};
        while (t!=F{1}) {
            ull ord{find_order(t, m)};
            ull i{0};
            while (ord>1) ord/=2, i++;
            F b{c.pow(1ull<<(m-i-1))};
            x=x*b;
            t=t*b*b;
            c=b*b;
            m=i;
        }

        return x;
    };
    ull cornacchia(ull p, ull u) {
        ull ra{p}, rb{u};
        while (ra*ra>p) {
            ull t{rb};
            rb=ra%rb;
            ra=t;
        }
        return rb;
    };

    template ExtendedGcdResult<int> extended_gcd<int>(int a, int b);
    template int gcd<int>(int a, int b);
    template unsigned long long gcd<unsigned long long>(unsigned long long a, unsigned long long b);
    template int power<int>(int b, long long e);
    template int modular_inverse<int>(const int &a, const int &mod);
    template int CRT<int>(std::vector<int> values, std::vector<int> modules);

    template ExtendedGcdResult<ecnt::Polynomial<int>> extended_gcd<ecnt::Polynomial<int>>(ecnt::Polynomial<int> a,
                                                                                             ecnt::Polynomial<int> b);
    template ecnt::Polynomial<int> power<ecnt::Polynomial<int>>(ecnt::Polynomial<int> b, long long e);

    template ExtendedGcdResult<ecnt::Polynomial<ecnt::fields::PrimeField>>
    extended_gcd<ecnt::Polynomial<ecnt::fields::PrimeField>>(ecnt::Polynomial<ecnt::fields::PrimeField> a,
                                                              ecnt::Polynomial<ecnt::fields::PrimeField> b);
    template ecnt::Polynomial<ecnt::fields::PrimeField>
    power<ecnt::Polynomial<ecnt::fields::PrimeField>>(ecnt::Polynomial<ecnt::fields::PrimeField> b, long long e);

    template int lift_scalar<int>(long long n, const int &reference);
    template ecnt::fields::PrimeField
    lift_scalar<ecnt::fields::PrimeField>(long long n, const ecnt::fields::PrimeField &reference);
}
