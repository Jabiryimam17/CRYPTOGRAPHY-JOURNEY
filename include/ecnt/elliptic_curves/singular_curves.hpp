#pragma once


namespace ecnt::affine{
    template<typename F>
    class TRP {//triple root curve
        F x, y;
        bool infinity{false};
    public:
        TRP(F x, F y);

        TRP();

        TRP operator+(const TRP& rhs) const;

        TRP operator-(const TRP& rhs) const;

        TRP operator-() const ;

        TRP operator*(long long s) const;

        bool operator==(const TRP& rhs) const {
            return infinity == rhs.infinity && (infinity || (x == rhs.x && y == rhs.y));
        }

        friend TRP operator*(long long s, const TRP& P) {
            return P*s;
        }

    };

    template<typename F>
    class DRP {
        F x,y,ra;//ra-sqrt of ra
        bool infinity{false};
    public:
        DRP(F x, F y, F ra);
        
        DRP(F ra);
        
        DRP operator+(const DRP& rhs) const;

        DRP operator-(const DRP& rhs) const;

        DRP operator-() const ;

        DRP operator*(long long s) const;

        bool operator==(const DRP& rhs) const {
            return ra == rhs.ra && infinity == rhs.infinity && (infinity || (x == rhs.x && y == rhs.y));
        }

        F iso() const;

        DRP inverse_iso(F g) const;


        friend DRP operator*(long long s, const DRP& P) {
            return P*s;
        }
    };
}