// Kurihara sums at precision 125. Build with C++17 and assertions enabled.
// Input: one rational Manin table and the prime list. No curve library.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Run with assertions enabled.
#endif
using namespace std;
using i64 = int64_t;
struct Prime {
    int q, g, trace;
    vector<int> lg;
    explicit Prime(int p, int ap) : q(p), g(2), trace(ap), lg(p,-1) {
        assert(q>=251 && q<=1449001 && (q-1)%125 == 0);
        for (int a=2; a*a<=q; ++a) assert(q%a);
        for (; g<q; ++g) {
            i64 x=1; int b=0;
            do { x=(x*g)%q; ++b; } while (x!=1);
            if (b==q-1) break;
        }
        assert(g<q);
        i64 x=1;
        for (int i=0; i<q-1; ++i) {
            assert(lg[x]==-1); lg[x]=i%125;
            x=x*g%q;
        }
        assert(lg[0]==-1 && lg[q-1]==0);
    }
};
struct Table {
    int N, scale;
    vector<int> v;
    static constexpr int empty=-999999;
    explicit Table(const string &fn) {
        ifstream f(fn); int rows;
        f >> N >> scale >> rows;
        assert(f && N==2724 && rows==5472 && scale==2);
        v.assign(N*N,empty);
        vector<int> units;
        for (int i=1;i<N;++i) if(gcd(i,N)==1) units.push_back(i);
        for(int s=0;s<rows;++s) {
            int c,d,z; f >> c >> d >> z;
            assert(f && c>=0 && c<N && d>=0 && d<N && abs(z)<100);
            for (int k:units) {
                int &u=v[N*(k*c%N)+k*d%N]; assert(u==empty); u=z;
            }
        }
        string spare; assert(!(f>>spare));
        for(int c=0;c<N;++c)for(int d=0;d<N;++d) {
            int u=v[c*N+d];
            assert((u!=empty)==(gcd(gcd(c,d),N)==1));
            if (u!=empty) {
                assert(u==-v[d*N+c]);
                assert(u==v[((N-c)%N)*N+d]);
                assert(u+v[d*N+((2*N-c-d)%N)]+v[((2*N-c-d)%N)*N+c]==0);
            }
        }
    }
    int phi(int c,int d)const {
        return v[(c%N)*N+d%N];
    }
    int direct(int a,int n)const {
        int c=0,d=1,z=phi(1,0);
        while(a) {
            int k=n/a, r=n%a, t=c+k*d;
            n=a; a=r; c=d; d=t; z+=phi(d,c);
        }
        return z;
    }
    int reverse(int a,int n)const {
        int z=phi(1,0);
        while(a) {
            z+=phi(n,a);
            int r=n%a; n=a; a=r;
        }
        return z;
    }
};
int residue(i64 x) {return int((x%125+125)%125);}
int main(int argc,char**argv){
    assert(argc==11);
    Table f(argv[1]);
    int inv=1;while(residue(inv*f.scale)!=1)++inv;
    int mode=stoi(argv[2]);assert(mode>=0 && mode<=2);
    vector<Prime> qs;
    for(int k=3;k<argc;k+=2) qs.emplace_back(stoi(argv[k]),stoi(argv[k+1]));
    const vector<int> ps={251,192251,1212251,1449001};
    const vector<int> traces={2,627,1377,-1498};
    for(size_t i=0;i<qs.size();i++) assert(qs[i].q==ps[i] && qs[i].trace==traces[i]);
    cout<<"N "<<f.N<<" scale "<<f.scale<<" origin "<<f.phi(1,0)<<" mode "<<mode<<'\n';
    for(auto &q:qs) cout<<' '<<q.q<<':'<<q.g;
    cout<<endl;
    for(size_t j=1;j<qs.size();++j) {
        constexpr size_t i=0;
        auto &q=qs[i],&r=qs[j];
        assert(q.q!=r.q && q.q==251 && i64(q.q)*r.q<=363699251);
        int n=q.q*r.q;
        assert(gcd(n,f.N)==1);
        using Grid=array<array<i64,125>,125>;
        static Grid vals,counts,other;
        vals={};counts={};other={};
        for(int a=1;a<=n/2;++a) {
            int x=q.lg[a%q.q], y=r.lg[a%r.q];
            if (x<0 || y<0) continue;
            counts[x][y]+=2;
            if(mode!=1)vals[x][y]+=2*f.direct(a,n);
            if(mode!=0)other[(125-x)%125][(125-y)%125]+=2*f.reverse(a,n);
        }
        if(mode==2)assert(vals==other);
        if(mode==1)vals=other;
        i64 all=0,total=0;
        for(int x=0;x<125;++x)for(int y=0;y<125;++y) {
            assert(counts[x][y]==i64(q.q-1)*(r.q-1)/15625);
            all+=vals[x][y];
            total+=vals[x][y]*x*y;
        }
        // The Hecke relation also checks both margins, with integers.
        auto check = [&](const Prime &p, const Prime &l, bool transpose) {
            array<i64,125> single{};
            for(int t=1;t<p.q;++t)
                single[p.lg[t]] += f.direct(t,p.q);
            int b=p.lg[l.q%p.q];
            for(int u=0;u<125;++u) {
                i64 sum=0;
                for(int v=0;v<125;++v) sum+=transpose ? vals[v][u] : vals[u][v];
                assert(sum==l.trace*single[u]-single[(u+b)%125]-single[(u-b+125)%125]);
            }
        };
        check(q,r,false);
        check(r,q,true);
        assert(residue(all)==0);
        cout<<q.q<<' '<<r.q<<' '<<residue(residue(total)*inv)<<' '<<all<<' '<<total<<endl;
    }
}
