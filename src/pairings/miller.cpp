#pragma once


#include <vector>
#include <ecnt/pairings/miller.hpp>
namespace ecnt::affine {

    template<typename F>
    F calc_miller(ull n, Point<F>& P, Point<F>& R, Point<F>& QA, Point<F>& QB) {
        assert((n*P).infinity);
        F bn{line_evaluate(P+R, {P.E}, QA)*line_evaluate(P,R, QB)}, bd{line_evaluate(P+R, {P.E}, QB)*line_evaluate(P,R, QA)};
        F rn{P.E.A(1)}, rd{rn};
        Point<F> jp{{P.E}}, kp{P}, jkp{P};
        while (n) {
            if (n&1) {
                rn = combine(rn, bn, kp, jp, jkp, QA, QB);
                rd = combine(rd, bd, kp, jp, jkp, QB, QA);
                jp += kp;
                jkp += kp;
            }
            bn = combine(bn, bn, kp, kp, kp+kp, QA, QB);
            bd = combine(bd, bd, kp, kp, kp+kp, QB, QA);
            jkp += kp;
            kp += kp;
            n>>=1;

        }
        return rn/rd;
    };

    template<typename F>
    F combine( F& jq, F& kq, Point<F>& PK, Point<F>& PJ, Point<F>& PJK, Point<F>& QA, Point<F>& QB) {
        return jq*kq*line_evaluate(PJ, PK, QA)*line_evaluate(PJK, {PK.E}, QB);
    };

    //modified tatelichenbaum pairing
    template<typename F>
    F mtate(ull n, Point<F>& P, Point<F>& Q) {
        assert((P.E.A.order_g()-1)%n==0);
        std::vector<Point<F>> forbidden{P, -Q, P-Q, {P.E}};
        Point<F> R{P.E.randp()};
        while (check_forbidden(forbidden, R)) R=P.E.randp();
        return calc_miller(n, P, {P.E}, Q+R, R);
    }

    template<typename F>
    bool check_forbidden(std::vector<Point<F>> forbidden, Point<F> P) {
        for (auto& PF : forbidden) {
            if (PF == P) return true;
        }
        return false;
    }

    // original atelichebaum paring
    template<typename F>
    F tate(ull n, Point<F>& P, Point<F>& Q) {
        ull q{P.E.A.order_g()};
        return mtate(n,P, Q).pow((q-1)/n);
    }

    // weil pairing
    template<typename F>
    F weil(ull n, Point<F>& S, Point<F>& T) {
        std::vector<Point<F>> forbidden{S, -T, S-T, {S.E}};
        Point<F> R{S.E.randp()};
        while (check_forbidden(forbidden, R)) R=S.E.randp();
        return calc_miller(n, T, R, S,{S.E})/calc_miller(n, S, {S.E}, T+R, R);
    }
}