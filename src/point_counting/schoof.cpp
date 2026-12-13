


#include <cmath>
#include <ecnt/point_counting/schoof.hpp>

namespace ecnt::affine {


    template<typename F>
    ll schoof_order_finder(const ECGS<F> &E) {
        ll q{E.A.order_g()};
        auto primes{schoof_primes(std::log(4*sqrt(q)), E.A.p)};
        std::vector<ll> values(primes.size());
        for (size_t i{0}; i < primes.size(); i++) {
            auto l{primes[i]};
            auto psil{PSI(l, E.polyform())};
            auto XP{calc_leftx(E, l, q)};
            auto YP{calc_lefty(E, XP,q,l)};
            values[i]=find_class(E, primes[i], q, XP, YP);
        }
        ll ord_es{compose_classes(primes, values)};
        ll right{q+1+2*static_cast<ll>(pow(q, 0.5))};
        return right/ord_es*ord_es;
    };

    std::vector<ll> schoof_primes(double lnM, long long p) {
        std::vector<ll> ps;
        double s = 0.0;                              // running sum of ln(l)
        for (ll n{2}; s <= lnM + 1e-9; ++n) {      // small margin keeps ">" strict
            if (n == p || !algorithms::is_prime_small(n)) continue;
            ps.push_back(n);
            s += std::log(static_cast<double>(n));
        }
        return ps;
    }



    template<typename F>
    PolynomialMod<F> calc_leftx(const ECGS<F>& E, ll l, ll q) {
        ll ql{q%l};
        Polynomial<F> psil(PSI(l, E.polyform()));
        auto EX{PolynomialMod<F>(E.polyform(), psil)};
        auto EXQS{EX.pow((q*q-1)/2)};
        auto [phiql, psiqls]{double_formx(ql, E)};//phi_ql, psi_ql^2
        auto [omgl, psiqlt]{double_formy(ql,E)}; // omega_l, psi_ql^3
        auto NX{PolynomialMod<F>(phiql, psil)}, DX{PolynomialMod<F>(psiqls, psil)};
        if (ql%2==0) DX=DX*EX*E.A(4);
        auto NY{PolynomialMod<F>(omgl, psil)}, DY{PolynomialMod<F>(psiqlt, psil)};
        auto XL{NX/DX},YXL{NY/DY};// xql, yql
        auto X{PolynomialMod<F>({E.A(0),E.A(1)}, psil)};
        auto XQS{X.pow(q*q)};

        auto LF{EX*(EXQS-YXL).pow(2)};
        auto M{LF/(XQS-XL).pow(2)};
        return M-XL-XQS;
    };
    template<typename F>
    PolynomialMod<F> calc_lefty(const ECGS<F>& E, PolynomialMod<F>& XP, ll q, ll l) {
        ll ql{q%l};
        auto EX{PolynomialMod<F>(E.polyform(), XP.modulus)};
        auto EXN{EX.pow((q*q-1)/2)};
        auto [omgl, psiqlt]{double_formy(ql,E)};
        auto NY{PolynomialMod<F>(omgl, XP.modulus)}, DY{PolynomialMod<F>(psiqlt, XP.modulus)};
        if (ql%2==0) DY=DY*(E.A(8))*(EX.pow(2));
        auto YL{NY/DY};

        auto [phiql, psiqls]{double_formx(ql, E)};//phi_ql, psi_ql^2
        auto NX{PolynomialMod<F>(phiql, XP.modulus)}, DX{PolynomialMod<F>(psiqls, XP.modulus)};

        auto XL{NX/DX};

        auto X{PolynomialMod<F>({E.A(0),E.A(1)}, XP.modulus)};
        auto XD{X.pow(q*q)-XL};

        auto m{(EXN-YL)/XD};
        return m*(XL-XP)-YL;

    }

    template<typename F>
    PolynomialMod<F> calc_righty(const ECGS<F>& E, ll j) {
        Polynomial<F> psil(PSI(j, E.polyform()));
        auto EX{PolynomialMod<F>(E.polyform(), psil)};
        auto [omgl, psiqlt]{double_formy(j,E)}; // omega_l, psi_ql^3
        auto NY{PolynomialMod<F>(omgl, psil)};
        auto DY{PolynomialMod<F>(psiqlt, psil)};
        if (j%2==0) DY=DY*(E.A(8))*(E.pow(2));
        return NY/DY;
    }
    template<typename F>
    bool check_equalf(const PolynomialMod<F>& left, ll j, ll q, const ECGS<F>& E) {
        Polynomial<F> psil(left.modulus);
        auto [phij, psijs]{double_formx(j, E, q)};
        auto NX{PolynomialMod<F>(phij, psil)}, DX{PolynomialMod<F>(psijs, psil)};
        return (NX/DX).pow(q)==left;
    }

    template<typename F>
    ll find_signf(const ECGS<F>& E, PolynomialMod<F>& YP, ll j) {
        return YP==calc_righty(E, j)?1:-1;
    }

    template<typename F>
    ll find_classw(const ECGS<F>& E, ll l, ll q) {
        if (!algorithms::quadratic_residue(q%l, l)) return 0;
        ll w{algorithms::tonelli_shanks(q%l, l)};
        if (!check_exists(E, w, l, q)) return 0;
        return find_signw(E, w, l, q)*w%l;
    };

    template<typename F>
   bool check_exists(const ECGS<F>& E,ll w, ll l, ll q) {
        ll ql{q%l};
        Polynomial<F> psil(PSI(l, E.polyform()));
        auto EX{PolynomialMod<F>(E.polyform(), psil)};

        auto [phiw, psiws]{double_formx(w, E)};//phi_ql, psi_ql^2
        auto NX{PolynomialMod<F>(phiw, psil)}, DX{PolynomialMod<F>(psiws, psil)};
        if (ql%2==0) DX=DX*EX*E.A(4);
        auto XW{NX/DX};

        auto X{PolynomialMod<F>({E.A(0),E.A(1)}, psil)};
        auto XQ{X.pow(q*q)};

        return algorithms::gcd(XQ-XW, psil)==E.A(1);
   }

    template<typename F>
    ll find_signw(const ECGS<F>& E, ll w, ll l, ll q) {
        ll ql{q%l};
        Polynomial<F> psil(PSI(l, E.polyform()));

        auto EX{PolynomialMod<F>(E.polyform(), psil)};
        auto EXN{EX.pow((q*q-1)/2)};

        auto [omgw, psiwt]{double_formy(w,E)};
        auto NY{PolynomialMod<F>(omgw, psil)}, DY{PolynomialMod<F>(psiwt, psil)};
        if (ql%2==0) DY=DY*(E.A(8))*(EX.pow(2));
        auto YW{NY/DY};

        return algorithms::gcd(EXN-YW, psil)==E.A(1)?-1:1;
    };



    template<typename F>
    ll find_class(const ECGS<F>& E, ll l, ll q, PolynomialMod<F>& XL, PolynomialMod<F>& YL,Polynomial<F>& psil) {
        for (ll j{1}; j < l/2; j++) {
            if (check_equalf(XL, j, q, E)) return find_signf(E, YL,j)*j%l;
        }
        return find_classw(E,l,q);
    }

    ll compose_class(std::vector<ll> &classes, std::vector<ll>& modules, ll q) {
        return algorithms::CRT(classes, modules);
    };



}