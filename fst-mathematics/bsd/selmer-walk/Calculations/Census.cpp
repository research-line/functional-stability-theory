// An independent C++17 enumeration for y^2 = x^3 - x^2 - 149 x + 753.
// No number-theory library. Compile with -O3 and assertions enabled.
// Output columns: q, #E(F_q), level (up to 4), two projective coordinates.
// The level -1 means that both cyclic factors have order divisible by 5.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Enable assertions for this computation
#endif
using Z = std::int64_t;
struct Point {
    int x=-1, y=0;
    bool operator==(const Point& v) const { return x==v.x && y==v.y; }
    bool inf() const { return x<0; }
};
int root(int n) {
    int a=static_cast<int>(std::sqrt(n));
    while ((a+1)*(a+1)<=n) ++a;
    while (a*a>n) --a;
    return a;
}

struct Curve {
    const int q;
    const Point O{};
    int red(Z x) const { x%=q; return static_cast<int>(x<0 ? x+q : x); }
    int rhs(Z x) const { return red(x*red(x*x-x-149)+753); }
    int power(Z a, int n) const {
        Z b=1;
        while (n) {
            if (n&1) b=b*a%q;
            n/=2; a=a*a%q;
        }
        return static_cast<int>(b);
    }
    int inverse(int a) const {
        assert(0<a && a<q);
        int h=q;
        Z u=0,v=1;
        while (a) {
            int k=h/a, b=h-k*a;
            Z w=u-k*v;
            h=a; a=b; u=v; v=w;
        }
        assert(h==1);
        return red(u);
    }
    Point point(int x, int y) const {
        x=red(x); y=red(y);
        assert(red(Z(y)*y)==rhs(x));
        return {x,y};
    }
    // Tonelli--Shanks. An x with no root is skipped.
    Point at(int x) const {
        Z a=rhs(x);
        if (!a) return point(x,0);
        if (power(a,(q-1)/2)!=1) return O;
        if (q%4==3) return point(x,power(a,(q+1)/4));
        int d=q-1, s=0;
        while (!(d&1)) { d/=2; ++s; }
        int z=2;
        while (power(z,(q-1)/2)==1) ++z;
        Z c=power(z,d), y=power(a,(d+1)/2), t=power(a,d);
        while (t!=1) {
            int i=0;
            Z b=t;
            while (b!=1) { b=b*b%q; ++i; assert(i<s); }
            Z f=power(c,1<<(s-i-1));
            c=f*f%q; t=t*c%q; y=y*f%q; s=i;
        }
        return point(x,static_cast<int>(y));
    }
    Point neg(Point P) const {
        return P.inf() ? O : Point{P.x,P.y ? q-P.y : 0};
    }
    Point add(Point P, Point Q) const {
        if (P.inf()) return Q;
        if (Q.inf()) return P;
        Z num,den;
        if (P.x==Q.x) {
            if (P.y!=Q.y || !P.y) return O;
            num=red(3*Z(P.x)*P.x-2*P.x-149); den=red(2*P.y);
        } else {
            num=Q.y-P.y; den=red(Q.x-P.x);
        }
        Z s=red(num*inverse(static_cast<int>(den)));
        int x=red(s*s+1-P.x-Q.x);
        return {x,red(s*(P.x-x)-P.y)};
    }
    Point mul(int n,Point P) const {
        Point v=O;
        while (n) {
            if (n&1) v=add(v,P);
            n/=2;
            if (n) P=add(P,P);
        }
        return v;
    }
    // If exactly one integer in the Hasse interval kills P, it is the order
    // of the group. Return zero if this test is inconclusive.
    int single(Point P) const {
        const int radius=root(4*q), lo=q+1-radius, hi=q+1+radius;
        const int step=1+root(hi-lo);
        assert(0<lo && step<180);
        std::array<int,512> index{};
        std::array<Point,180> baby;
        auto slot=[&](Point T) {
            std::uint32_t k=std::uint32_t(T.x)*2654435761U+std::uint32_t(T.y)*97U;
            k>>=23;
            while (index[k] && !(baby[index[k]-1]==T)) k=(k+1)%512;
            return k;
        };
        Point R=O;
        for (int i=0;i<step;++i) {
            unsigned k=slot(R);
            if (index[k]) return 0;
            baby[i]=R; index[k]=i+1;
            R=add(R,P);
        }
        Point T=neg(mul(lo,P)), back=neg(R);
        int hit=0;
        for (int u=lo;u<=hi;u+=step) {
            int i=index[slot(T)]-1;
            if (i>=0 && u+i<=hi) {
                if (hit) return 0;
                hit=u+i;
            }
            T=add(T,back);
        }
        assert(hit && mul(hit,P).inf());
        return hit;
    }
    int direct() const {
        std::vector<unsigned char> counts(q,0);
        for (Z i=0;i<q;++i) ++counts[i*i%q];
        int m=1;
        for (int x=0;x<q;++x) m+=counts[rhs(x)];
        return m;
    }
    int size(Point P,Point Q,int& fallback) const {
        if (q<3000) return direct();
        int m=single(P);
        if (!m) m=single(Q);
        if (m) return m;
        int n=0;
        for (int x=0;x<q && n<10;++x) {
            Point T=at(x);
            if (T.inf()) continue;
            ++n;
            m=single(T);
            if (m) return m;
        }
        ++fallback;
        return direct();
    }
    // Inputs have 5-power order. Determine the actual order.
    int order5(Point P) const {
        int n=1;
        while (!P.inf()) { P=mul(5,P); n*=5; assert(n<=2*q); }
        return n;
    }
    int log5(Point gen,Point target,int bound) const {
        Point t=O;
        for (int i=0;i<bound;++i) {
            if (t==target) return i;
            t=add(t,gen);
        }
        assert(t.inf());
        return -1;
    }
    bool cyclic(int m,Point P,Point Q) const {
        int m0=m;
        while (m0%5==0) m0/=5;
        int size5=m/m0;
        if (size5==5) return true;
        Point G=O;
        int ord=1;
        for (int x=-2;x<q;++x) {
            Point R=(x==-2 ? P : x==-1 ? Q : at(x));
            if (R.inf()) continue;
            Point T=mul(m0,R);
            if (T.inf()) continue;
            int d=order5(T);
            assert(size5%d==0);
            if (d==size5) return true;
            if (d>ord) { std::swap(d,ord); std::swap(T,G); }
            // In a cyclic 5-group the subgroups form a chain.
            if (log5(G,T,ord)<0) return false;
        }
        assert(false);
        return false;
    }
    void row(int& fallback) const {
        Point P=point(-13,18), Q=point(7,-2);
        int m=size(P,Q,fallback);
        assert(Z(m-q-1)*(m-q-1)<=4*q);
        int j=0, b=1;
        while (j<4 && (q-1)%(5*b)==0 && m%(5*b)==0) { b*=5; ++j; }
        if (j>0 && !cyclic(m,P,Q)) j=-1;
        int u=0,v=0;
        if (j>0) {
            Point U=mul(m/b,P), V=mul(m/b,Q);
            int a=order5(U), c=order5(V), h=std::max(a,c);
            assert(b%h==0);
            if (h>1) {
                int t=a>=c ? log5(U,V,h) : log5(V,U,h);
                assert(t>=0);
                u=b/h; v=t*u;
                if (c>a) std::swap(u,v);
            }
        }
        std::cout << q << '\t' << m << '\t' << j << '\t' << u << '\t' << v << '\n';
    }
};
int main(){
    std::ios::sync_with_stdio(false);
    constexpr int limit=25000000;
    std::vector<bool> composite(limit+1,false);
    for (int i=2;i*i<=limit;++i) if (!composite[i])
        for (int j=i*i;j<=limit;j+=i) composite[j]=true;
    int fallback=0;
    for (int q=11;q<=limit;q+=5)
        if (!composite[q] && 2724%q) Curve{q}.row(fallback);
    std::cerr << "direct fallback above 2999: " << fallback << '\n';
}
