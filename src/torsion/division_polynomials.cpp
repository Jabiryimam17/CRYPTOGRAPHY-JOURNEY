#pragma once
#include <stdexcept>
#include <ecnt/torsion/division_polynomials.hpp>
#include <ecnt/polynomials/algorithms.hpp>
namespace ecnt::affine {
    const std::vector<int> psieconfigs{0, 2, -1, -2, 1}, psioconfigs{2, 0, -1, 1}, phiconfigs{0,1,-1}, omegaconfigs{2, -1, -2, 1};
    template<typename F>
    Polynomial<F> PSI(ll n, const Polynomial<F>& E) {
        F _0{E[0]-E[0]};//assums poly vector is non empty for P=0
        if (n < 0) return n % 2 ? PSI(-n, E) : -PSI(-n, E);        if (n<5) return base_PSI(n, E);
        return n%2?psi_odd(n, E):psi_even(n, E);
    }

    template<typename F>
    Polynomial<F> base_PSI(ll n, const Polynomial<F>& E) {
        F _0{E[0]-E[0]};//assums poly vector is non empty for P=0
        F _1{algorithms::lift_scalar(1,_0)};

        F _2{algorithms::lift_scalar(2,_0)};
        F _3{algorithms::lift_scalar(3,_0)};
        F _4{algorithms::lift_scalar(4,_0)};
        F _5{algorithms::lift_scalar(5,_0)};
        F _8{algorithms::lift_scalar(8,_0)};
        F _12{algorithms::lift_scalar(12,_0)};
        F _6{algorithms::lift_scalar(6,_0)};
        F _20{algorithms::lift_scalar(20,_0)};
        F _16{algorithms::lift_scalar(16, _0)};
        //E:y^2=x^3+Ax+B
        switch (n) {
            case 0:return Polynomial<F>{};
            case 1:return Polynomial<F>{{_1}};
            case 2:return Polynomial<F>{{_1}};
            case 3:return Polynomial<F>{{-(E[1]*E[1]),_12*E[0], _6*E[1], _0,_3}};
            default:return 2*Polynomial<F>{{-(E[1]^3)-(_8*E[0]*E[0]), -(_4*E[0]*E[1]), -(_5*E[1]*E[1]), _20*E[0], _5*E[1], _0, _1}};
        }
    }
    template<typename F>
    Polynomial<F> psi_even(ll n, const Polynomial<F>& E) {
        ll m{n/2};
        std::vector<Polynomial<F>> polys(psieconfigs.size());
        for (int i{0}; i < polys.size(); i++) polys[i]=PSI(m+psieconfigs[i], E);
        auto L{polys[1]*polys[2]*polys[2]};
        auto R{(polys[3]*polys[4]*polys[4])};
        return {polys[0]*(L-R)};
    }

    template<typename F>
    Polynomial<F> psi_odd(ll n, const Polynomial<F>& E) {
        ll m{n/2};
        F _0{E[0]-E[0]};//assums poly vector is non empty for P=0
        F _16{algorithms::lift_scalar(16, _0)};
        std::vector<Polynomial<F>> polys(psioconfigs.size());
        for (int i{0}; i < polys.size(); i++) polys[i]=PSI(m+psioconfigs[i], E);
        auto L{polys[0]*polys[1]*polys[1]*polys[1]};
        auto  R{polys[2]*polys[3]*polys[3]*polys[3]};
        if (m%2) R=_16*E*E*R;
        else L=_16*E*E*L;
        return L-R;
    }

    template<typename F>
    Polynomial<F> PHI(ll m, const Polynomial<F>& E) {
        F _0{E[0]-E[0]};//assums poly vector is non empty for P=0
        F _1{algorithms::lift_scalar(1,_0)};
        F _4{algorithms::lift_scalar(4, _0)};
        std::vector<Polynomial<F>> polys(phiconfigs.size());
        for (int i{0}; i < polys.size(); i++) polys[i]=PSI(m+phiconfigs[i], E);
        auto X{Polynomial<F>{{_0, _1}}};
        auto L{X * polys[0] * polys[0]};
        auto R{polys[1]*polys[2]};
        if (m%2) R=_4*E*R;
        else L=_4*E*L;
        return {L-R};

    }

    template<typename F>
    Polynomial<F> OMEGA(ll m, const Polynomial<F>& E) {
        std::vector<Polynomial<F>> polys(omegaconfigs.size());
        for (int i{0}; i < polys.size(); i++) polys[i]=PSI(m+omegaconfigs[i], E);
        auto L{polys[0]*polys[1]*polys[1]};
        auto R{polys[2]*polys[3]*polys[3]};
        F _0{E[0]-E[0]};//assums poly vector is non empty for P=0
        F _2{algorithms::lift_scalar(2,_0)};

        return m%2?(L-R):(L-R)/_2;
    }

    template<typename F>
    Point<F> double_point(ll n, Point<F>& P) {
        if (P.infinity) return P;
        if (n==0) return {P->E};
        if (n==1) return P;
        if (n==-1) return -P;
        F x{P.x}, y{P.y};
        F _0{x-x};
        F _1{algorithms::lift_scalar(1,_0)};
        F _2{algorithms::lift_scalar(2, _0)};
        Polynomial<F> E{{P->E.B, P->E.A, _0, _1}};
        auto phin{PHI(n, E)};
        auto psin{PSI(n, E)};
        auto omegan{OMEGA(n, E)};
        F xdr{(n%2?_1:_2*y)*psin.evaluate(x)};
        if (xdr==_0) return {P->E};
        F xr{phin.evaluate(x)/(xdr^2)};
        F ynr{(n%2?y:_1)*omegan.evaluate(x)};
        F ydr{(n%2?_1:_2*y)*psin.evaluate(x)};
        F yr{ynr/(ydr^3)};
        return {xr,yr,P->E};
    }


    template<typename F>
    bool check_ntorsion(ll n, Point<F>& P) {
        if (P.infinity) return true;
        if (n==0) return true;
        if (n==1) return P.infinity;
        if (n==-1) return P.infinity;
        F x{P.x}, y{P.y};
        F _0{x-x};
        F _1{algorithms::lift_scalar(1,_0)};
        F _2{algorithms::lift_scalar(2, _0)};
        Polynomial<F> E{{P->E.B, P->E.A, _0, _1}};
        auto psin{PSI(n, E)};
        F xdr{(n%2?_1:_2*y)*psin.evaluate(x)};
        return xdr==_0;
    }

    template<typename F>
    std::pair<Polynomial<F>, Polynomial<F>> double_formx(ll n, const ECGS<F>& E) {
        auto D{PSI(n, E.polyform())}, N{PHI(n, E.polyform())};
        return {N, D*D};
    };

    template<typename F>
    std::pair<Polynomial<F>, Polynomial<F>> double_formy(ll n, const ECGS<F>& E) {
        auto N{OMEGA(n, E.polyform())},D{PSI(n, E.polyform())};
        return {N, D*D*D};
    };

}

