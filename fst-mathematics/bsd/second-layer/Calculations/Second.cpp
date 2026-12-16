// Independent check via signed nearest remainder instead of Euclid floor.
#include <fstream>
#include <algorithm>
#include <cassert>
#include <array>
#include <iostream>
#include <numeric>
#include <future>
#include <cstdint>
#include <cstdlib>
#include <set>
#include <string>
#ifdef NDEBUG
#error Enable assertions
#endif
using Z = long long;
constexpr Z N=2724,q=2318249,Q=q*q,A=125;
using R = std::array<Z,25>;
std::int8_t V[N*N];

Z val(Z x, Z y) {
    Z d0=0,d1=1,total=0;
    while(x!=0) {
        Z digit=y/x, r=y%x;
        if(2*std::abs(r)>std::abs(x)){
            int s=((x<0)==(r<0)?1:-1);
            digit+=s;
            r-=x*s;
        }
        Z d=digit*d1+d0;
        d0=d1;
        d1=d%N;
        int v=V[((d1+N)%N)*N+(d0+N)%N];
        assert(v>=-3 && v<=3);
        total+=v;
        y=x;x=r;
    }
    assert(std::abs(y)==1);
    return total;
}

Z powm(Z x,Z k,Z m) {
    if(k==0)return 1;
    auto h=(__int128_t)powm(x,k/2,m);
    Z z=h*h%m;
    return k&1?(__int128_t)z*x%m:z;
}

R run(Z start,Z branch) {
    R res{};
    for(Z i=start;i<=q/2;i+=5){
        Z a=powm(i,q,Q);
        assert(a%q==i && powm(a,q-1,Q)==1);
        a=(__int128_t)a*(1+branch*q)%Q;
        // Sum the classes +/-w in the 125-variable first.
        for(Z j=0,w=1;j<25;j++,w=w*2%A){
            for(Z u:{w,w*57%A}) {
                Z lhs=a*A, rhs=u*Q;
                res[j]+=val(lhs+rhs,Q*A)+val(lhs-rhs,Q*A);
            }
        }
    }
    return res;
}
int main(int argc,char **argv) {
    assert(argc==2);
    Z branch=std::stoll(argv[1]);
    assert(0<=branch&&branch<q);
    std::ifstream f("Manin2724.txt");
    int n,d,r;
    assert(f>>n>>d>>r);
    assert(n==N&&r==5472&&d==2);
    std::fill(V,V+N*N,10);
    for(int i=0;i<r;i++){
        int a,b,z;
        assert(f>>a>>b>>z);
        assert(a>=0&&a<N&&b>=0&&b<N&&z>=-3&&z<=3);
        for(int k=1;k<N;k++)if(std::gcd(k,n)==1){
            auto &t=V[(k*a%N)*N+(k*b%N)];
            assert(t==10);
            t=z;
        }
    }
    std::set<int> seen;
    R base{};
    for(int j=0,w=1;j<25;j++,w=w*2%125) {
        for(int u:{w,w*57%125}) {
            base[j]+=val(u,125);
            seen.insert(u);seen.insert(125-u);
        }
    }
    assert(seen.size()==100&&57*57%125==124&&powm(2,25,125)==57);
    std::array<std::future<R>,5> jobs;
    for(int i=0;i<5;i++)jobs[i]=std::async(std::launch::async,run,i+1,branch);
    R total{};
    for(auto &job:jobs) {
        R piece=job.get();
        for(int j=0;j<25;j++)total[j]+=piece[j];
    }
    for(auto &row:{base,total}){
        for(int j=0;j<25;j++)std::cout<<(j?" ":"")<<row[j];
        std::cout<<"\n";
    }
}

