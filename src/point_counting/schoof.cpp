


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
            values[i]=find_class(E, primes[i], q);
        }
        return compose_class(values, primes, q);
    };

    std::vector<ll> schoof_primes(double lnM, long long p) {
        std::vector<ll> ps;
        double s{0.0};                              // running sum of ln(l)
        for (ll n{2}; s <= lnM + 1e-9; ++n) {      // small margin keeps ">" strict
            if (n == p || !algorithms::is_prime_small(n)) continue;
            ps.push_back(n);
            s += std::log(static_cast<double>(n));
        }
        return ps;
    }




    // finds a mod l where there does not exist a point (x,y) such that (x^(q*q),y^(q*q))!=+-(q%l)(x,y)
    template<typename F>
    ll find_classw(const ECGS<F>& E, ll l, ll q,PolynomialMod<F>& EX, PolynomialMod<F>& XQ, PolynomialMod<F>& EQ, Polynomial<F>& psil) {
        if (!algorithms::quadratic_residue(q%l, l)) return 0;
        ll w{algorithms::tonelli_shanks(q%l, l)};
       auto [XW,YW]{point_k(E, EX, psil, w)};
        if (coprime(XQ-XW, psil)) return 0;
        return 2*(coprime(EQ-YW, psil)?l-w:w)%l;
    };







    template<typename F>
    ll find_class(const ECGS<F>& E, ll l, ll q) {
        if (l==2) return handle_two(E,q);
        Polynomial<F> psil{PSI(l, E.polyform())};
        PolynomialMod<F> EX{E.polyform(), psil};
        PolynomialMod<F> X{{E.A(0), E.A(1)}, psil};


        PolynomialMod<F> XQ{X.pow(q)};
        PolynomialMod<F> XQS{XQ.pow(q)};
        PolynomialMod<F> EN{EX.pow((q-1)/2)};
        PolynomialMod<F> EXN{EN.pow(q+1)};

        auto [XK, YK]{point_k(E, EX, psil, q%l)};

        auto D{XQS-XK};
        if (coprime(D, psil)) {
            auto mu{(EXN-YK)/D};
            auto XP{EX*mu*mu-XK-XQS};
            auto YP{mu*(XK-XP)-YK};
            for (ll j{1}; j <= l/2; j++) {
                auto [XJ, YJ]{point_k(E, EX, psil, j)};
                if (XJ.pow(q)==XP) return (YP==YJ.pow(q)*EN)?j:l-j;
            }
        }

        return find_classw(E,l,q, EX, XQ, EN, psil);
    }

    template<typename F>
    ll handle_two(const ECGS<F>& E, ll q) {
        PolynomialMod<F> X{{E.A(0), E.A(1)}, E.polyform()};
        PolynomialMod<F> XQ{X.pow(q)};
        return algorithms::gcd((XQ-X).value, E.polyform()).degree()==0?1:0;
    };

    ll compose_class(const std::vector<ll> &classes, const std::vector<ll>& modules, ll q) {
        ll M{1};
        for (auto& p:modules) M*=p;
        ll t{algorithms::CRT(classes, modules)};
        return q+1-t+(2*t>M?M:0);
    };

    template<typename F>
    std::pair<PolynomialMod<F>, PolynomialMod<F>> point_k(const ECGS<F>& E, const PolynomialMod<F>& EX, const Polynomial<F>& psil, ll k) {
       auto [phik, psikd]{double_formx(k,E)};
        auto [omk, psit]{double_formy(k,E)};
        PolynomialMod<F> NX(phik, psil), DX(psikd, psil);
        PolynomialMod<F> NY(omk, psil), DY(psit, psil);
        if (k%2==0) {
            DX=DX*EX*E.A(4);
            DY=DY*EX*EX*E.A(8);
        }
        return {NX/DX, NY/DY};
    };

    template<typename F>
    bool coprime(const PolynomialMod<F>& a, Polynomial<F>& psil) {
        return algorithms::gcd(a.value, psil).degree()==0;
    };




}