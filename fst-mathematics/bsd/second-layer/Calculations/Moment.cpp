// An exact additive Cauchy transform. Lift first to the integers.
// All data have absolute value < 256. The kernel uses residues in [0,q).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
#include <atomic>
#include <chrono>
#ifdef NDEBUG
#error Enable assertions
#endif
using Z = std::int64_t;
using U = std::uint64_t;
using W = __uint128_t;
using Vec = std::vector<U>;
using Row = std::array<Z,25>;
constexpr int N=2724;
constexpr U P=29ULL*(1ULL<<57)+1;
constexpr U R=U((W(1)<<64)%P);
inline U add(U x,U y) { U r=x+y; return r>=P?r-P:r; }
inline U sub(U x,U y) { return x>=y?x-y:x+P-y; }
inline U mul(U x,U y) {
    W s=W(x)*y;
    U k=U(s)*(P-2);
    U z=U((s+W(k)*P)>>64);
    return z>=P?z-P:z;
}
U power(U a,U e,U m){
    U r=1;
    while(e){
        if(e&1) r=W(r)*a%m;
        a=W(a)*a%m;
        e>>=1;
    }
    return r;
}
int q,aq,sz;
std::vector<int> inv,logq;
inline int rem(Z x){ x%=q; return int(x<0?x+q:x); }
inline U enc(Z a){ return U(W(a<0?Z(P)+a:a)*R%P); }
Vec wf,wi,kernel;

void fft(Vec& a,bool rev) {
    // Forward decimation in frequency, inverse decimation in time.
    for(int h=rev?1:sz/2;h>=1&&h<sz;h=rev?h*2:h/2) {
        const U* w=(rev?wi:wf).data()+h;
        for(int i=0;i<sz;i+=h*2) {
            U* x=a.data()+i;
            U* y=x+h;
            if(rev) {
                for(int j=0;j<h;++j){
                    U A=x[j], B=mul(y[j],w[j]);
                    x[j]=add(A,B);
                    y[j]=sub(A,B);
                }
            } else {
                for(int j=0;j<h;++j){
                    U A=x[j], B=y[j];
                    x[j]=add(A,B);
                    y[j]=mul(sub(A,B),w[j]);
                }
            }
        }
    }
}

void init_fft() {
    assert(U(2)*256*q*q<P && P*(P-2)==U(-1));
    sz=1;while(sz<2*q-1)sz*=2;
    U g=3;
    while(power(g,(P-1)/2,P)!=P-1) ++g;
    assert(power(g,P-1,P)==1);
    wf.resize(sz);wi.resize(sz);
    for(int h=1;h<sz;h*=2) {
        U v=power(g,(P-1)/(2*h),P);
        assert(power(v,h,P)==P-1);
        U w=enc(v), z=enc(power(v,P-2,P));
        wf[h]=wi[h]=R;
        for(int j=1;j<h;++j){
            wf[h+j]=mul(w,wf[h+j-1]);
            wi[h+j]=mul(z,wi[h+j-1]);
        }
    }
    kernel.assign(sz,0);
    for(int i=1;i<q;++i) kernel[i]=enc(inv[q-i]);
    fft(kernel,false);
    U scale=enc(power(sz,P-2,P));
    for(auto& x:kernel)x=mul(x,scale);
}

void transform(const std::vector<std::int16_t>& f,std::vector<int>& out) {
    Vec a(sz,0);
    for(int i=0;i<q;++i)a[i]=enc(f[i]);
    fft(a,false);
    for(int i=0;i<sz;++i)a[i]=mul(a[i],kernel[i]);
    fft(a,true);
    out.resize(q);
    for(int i=0;i<q;++i){
        U v=mul(i+q<sz?add(a[i],a[i+q]):a[i],1);
        Z z=v>P/2?Z(v)-Z(P):Z(v);
        assert(std::abs(z)<=Z(q)*q*256);
        out[i]=rem(z);
    }
    for(int t: {0,1,q/3,q-1}){
        Z v=0;
        for(int r=0;r<q;++r) v+=Z(f[r])*inv[r<t?r-t+q:r-t];
        assert(rem(v)==out[t]);
    }
}

std::int8_t V[N][N];
std::uint16_t index_h[N][N];
int idx[125];
int symbol(Z x,Z y){
    if(y==0)return 0;
    x%=y; if(x<0)x+=y;
    Z c=0,d=1;
    int val=0;
    while(x!=0){
        Z b=y/x,r=y%x;
        Z t=c+b*d;
        c=d;d=t;
        y=x;x=r;
        int e=V[d%N][c%N];
        assert(e!=99); val+=e;
    }
    return val;
}
struct Cell {
    int a,b,c,d,tot,inf,moment;
    std::vector<std::int16_t> y;
    std::vector<int> psi;
    void prep() {
        y.resize(q);
        Z s=0,w=0;
        for(int r=0;r<q;++r) {
            int v=symbol(a+Z(r)*c,Z(q)*c)-symbol(b+Z(r)*d,Z(q)*d);
            assert(std::abs(v)<256);
            y[r]=std::int16_t(v);s+=v;w+=Z(r)*v;
        }
        inf=symbol(Z(q)*a,c)-symbol(Z(q)*b,d);
        tot=aq*V[c%N][d%N];
        assert(s+inf==tot);
        moment=rem(w);
        transform(y,psi);
    }
    // g=(A B; C D) below is the original edge after swap and sign,
    // before right multiplication by h^{-1}.
    int weight(Z A,Z B,Z C,Z D,int w,int v) const {
        Z x=rem(A*d-B*c), y0=rem(B*a-A*b);
        Z z=rem(C*d-D*c), t=rem(D*a-C*b);
        Z m0,m1;
        if(!z) {
            assert(x && t);
            m0=tot-inf;
            m1=rem(rem(x*moment-y0*m0)*Z(inv[t]));
        } else {
            Z det=A*D-B*C;
            assert(det==1||det==-1);
            Z u=inv[z],r=t*u%q;
            m0=tot-y[r];
            m1=rem(rem(-x*m0-det*u*psi[r])*u);
        }
        return rem(m0*w+m1*v);
    }
    void drop(){
        std::vector<std::int16_t>().swap(y);
        std::vector<int>().swap(psi);
    }
};
std::vector<Cell> cells;
void init_cells(){
    std::ifstream f("Manin2724.txt");
    int n,d,r;
    assert(f>>n>>d>>r);
    assert(n==N&&d==2&&r==5472);
    for(auto& row:V)for(auto& x:row)x=99;
    std::vector<int> units;
    for(int k=1;k<N;k++)if(std::gcd(k,N)==1)units.push_back(k);
    for(int i=0;i<r;++i){
        int c,d,z;assert(f>>c>>d>>z);
        assert(c>=0&&c<N&&d>=0&&d<N&&std::abs(z)<=3);
        for(int k:units){
            auto& v=V[k*c%N][k*d%N];assert(v==99);v=z;
        }
    }
    std::fill(idx,idx+125,-1);
    for(int i=0,j=1;i<100;++i,j=2*j%125) {
        assert(idx[j]==-1);idx[j]=i%25;
    }
    int left=5472*int(units.size());
    for(int c=1;c<=N&&left;++c) for(int d=0;d<=c;++d) {
        if(index_h[c%N][d%N]||std::gcd(c,d)!=1) continue;
        int a=0;
        if(c>1)for(a=1;a<c&&(a*d)%c!=1;++a) {}
        int b=(a*d-1)/c;
        assert(a*d-b*c==1);
        cells.push_back({a,b,c,d,0,0,0,{},{}});
        for(int k:units)for(int sw=0;sw<2;++sw)for(int neg=0;neg<2;++neg){
            int x=k*(neg?N-c:c)%N, y=k*d%N;
            if(sw)std::swap(x,y);
            auto& t=index_h[x][y];
            assert(V[x][y]==(sw?-1:1)*V[c%N][d%N]);
            if(!t){t=4*cells.size()+2*sw+neg;--left;}
        }
    }
    assert(!left && V[1][0]==0);
    std::cout<<"orbits "<<cells.size()<<" last "<<cells.back().c<<"\n";
}

void init_log(){
    inv.assign(q,0);logq.assign(q,0);
    inv[1]=1;
    for(int i=2;i<q;++i)inv[i]=int(q-Z(q/i)*inv[q%i]%q);
    for(int i=1;i<q;++i){
        assert(Z(i)*inv[i]%q==1);
        Z a=power(i,q,Z(q)*q);
        assert(a%q==i);logq[i]=rem(((i-a)/q)*inv[i]);
    }
}
int ell(Z x){
    int i=x%q;
    assert(i);return rem(logq[i]+(x/q)*inv[i]);
}
// Relative length-one edges. The first is infinity to zero.
Z path(Z den,Z num,int lo,int hi,int w,int v){
    Z A=0,B=1,C=1,D=0,sum=0;
    for(;;){
        int k=index_h[C%N][D%N],id=(k>>2)-1;
        assert(id>=0);
        if(lo<=id&&id<hi) {
            Z a=A,b=B,c=C,d=D;
            if(k&2){std::swap(a,b);std::swap(c,d);}
            if(k&1){a=-a;c=-c;}
            int y=cells[id].weight(a,b,c,d,w,v);
            sum+=(k&2)?-y:y;
        }
        if(!num) break;
        Z b=den/num,r=den%num;
        Z a1=b*A+B,c1=b*C+D;
        B=A;D=C;A=a1;C=c1;
        den=num;num=r;
    }
    return rem(sum);
}
Row partial(int lo,int hi,int first,int last){
    Row result{};
    int c=ell(125);
    for(int x=first;x<last;++x){
        int i=idx[x%125];
        if(i<0||x%q==0)continue;
        int w=rem(ell(x)-c),v=rem(125LL*inv[x%q]);
        result[i]+=path(125*q,x,lo,hi,w,v);
    }
    for(auto& x:result)x=rem(x);
    return result;
}
void printrow(const Row& r){
    for(auto v:r)std::cout<<" "<<v;
    std::cout<<"\n"<<std::flush;
}
Row brute(){
    Row result{};
    Z m=Z(q)*q;
    for(int a=1;a<m;++a)if(a%q)for(int u=1;u<125;++u) if(u%5) {
        int i=idx[u*(m%125)%125];
        result[i]+=Z(ell(a))*symbol(Z(125)*a+u*m,125*m);
    }
    for(auto& x:result)x=rem(rem(x)*Z(inv[2]));
    return result;
}
int main(int argc,char** argv){
    assert(argc==7);
    q=std::stoi(argv[1]);aq=std::stoi(argv[2]);
    int first=std::stoi(argv[3]),stop=std::stoi(argv[4]);
    int chunk=std::stoi(argv[5]),threads=std::stoi(argv[6]);
    assert(q>=7&&q<=2318249&&q%5&&std::gcd(q,N)==1);
    assert(std::abs(aq)<=3050&&first>=0&&stop>first&&chunk>0&&chunk<=1374&&threads>0&&threads<=6);
    init_log();init_cells();init_fft();
    int last=std::min(stop,int(cells.size()));
    assert(first<last);
    Row result{};
    auto zero=std::chrono::steady_clock::now();
    for(int lo=first;lo<last;lo+=chunk){
        int hi=std::min(lo+chunk,last);
        std::atomic<int> next{lo};
        std::vector<std::thread> writers;
        for(int i=0;i<threads;++i)writers.emplace_back([&]{
            int id;
            while((id=next.fetch_add(1))<hi)cells[id].prep();
        });
        for(auto& w:writers)w.join();
        long prep=std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::steady_clock::now()-zero).count();
        std::vector<Row> pieces(threads);
        writers.clear();
        int n=125*q/2;
        for(int i=0;i<threads;++i)writers.emplace_back([&,i]{
            pieces[i]=partial(lo,hi,1+n*i/threads,1+n*(i+1)/threads);
        });
        for(auto& w:writers)w.join();
        for(int j=lo;j<hi;++j)cells[j].drop();
        for(auto& r:pieces)for(int i=0;i<25;++i)result[i]=rem(result[i]+r[i]);
        std::cout<<"covered "<<first<<" "<<hi<<" cumulative";printrow(result);
        std::cerr<<"elapsed ms prep "<<prep<<" incl. queries "
          <<std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::steady_clock::now()-zero).count()<<"\n";
    }
    if(!first&&last==int(cells.size())&&q<=510){
        Row check=brute();
        std::cout<<"direct";printrow(check);assert(result==check);
    }
    std::cout<<"output";printrow(result);
}
