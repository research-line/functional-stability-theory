// Real Manin sums for E=2724a1 in one tame coset of Z_q^*.
// Every value before the last halving is twice the normalized symbol.
// clang++ -std=c++17 -O3 -pthread -Wall -Wextra -Werror Measure.cpp -o Measure
#include <array>
#include <functional>
#include <string>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <thread>
#include <vector>
#ifdef NDEBUG
#error Run with assertions
#endif
using Z = std::uint64_t;
using I = std::int64_t;
using Row = std::array<I,25>;
constexpr int N=2724, nc=4;
constexpr Z q=2318249, m=q*q, M=125*m;
std::int8_t table[N][N];
std::array<int,125> index5;

Z power(Z x, Z k, Z n) {
    Z y=1;
    while (k) {
        if (k&1) y=((__uint128_t)x*y)%n;
        k/=2;
        x=((__uint128_t)x*x)%n;
    }
    return y;
}

void setup() {
    std::ifstream f("Manin2724.txt");
    int n,den,rows;
    assert(f>>n>>den>>rows);
    assert(n==N&&den==2&&rows==5472);
    std::vector<int> units;
    for (int i=1;i<N;i++) if (std::gcd(i,N)==1) units.push_back(i);
    for (auto &row:table) for (auto &x:row) x=99;
    for (int i=0;i<rows;i++) {
        int c,d,z;
        assert(f>>c>>d>>z);
        assert(-3<=z&&z<=3&&0<=c&&c<N&&0<=d&&d<N);
        for (auto k:units) {
            auto &a=table[k*c%N][k*d%N];
            assert(a==99);
            a=z;
        }
    }
    assert(table[1][0]==0&&units.size()==904);
    index5.fill(-1);
    Z x=1;
    for(int i=0;i<100;i++){
        assert(index5[x]==-1);
        index5[x]=i%25;
        x=x*2%125;
    }
    assert(x==1);
}

int symbol(Z top,Z den) {
    assert(top<den&&den<=M);
    Z c=0,d=1;
    int out=0;
    while(top){
        Z a=den/top,r=den%top;
        den=top;top=r;
        Z n=c+a*d;
        c=d;d=n;
        int w=table[d%N][c%N];
        assert(w!=99);
        out+=w;
    }
    assert(d<=M);
    return out;
}

void line(Row &row,Z a,Z n) {
    Z x=a*125;
    for (int u=1;u<125;u++) {
        x+=n;
        if (x>=125*n) x-=125*n;
        if (u%5) row[index5[u]]+=symbol(x,125*n);
    }
}

void sum(Row &row,Z lo,Z hi,Z branch) {
    for(Z i=lo;i<hi;i++){
        Z a=power(i,q,m);
        assert(a%q==i);
        if (branch) a=(a+q*((branch*i)%q))%m;
        if (i<20) {
            assert(branch || power(a,q-1,m)==1);
            Row f{},g{};
            line(f,a,m);line(g,m-a,m);
            assert(f==g);
        }
        line(row,a,m);
    }
}

void output(const char *name, const Row &v) {
    std::cout<<name;
    for(auto x:v) std::cout<<" "<<x;
    std::cout<<"\n";
}
int main(int argc,char **argv){
    setup();
    assert(argc==2);
    Z br=std::stoull(argv[1]);
    assert(br<q);
    assert(symbol(1,49)==-1 && symbol(27,49)==-1);
    Row base{};
    line(base,0,1);
    for(auto &x:base) {assert(x%2==0);x/=2;}
    output("base",base);
    constexpr Z h=(q-1)/2;
    std::array<std::thread,nc> jobs;
    std::array<Row,nc> parts{};
    for(int j=0;j<nc;j++) jobs[j]=std::thread(sum,std::ref(parts[j]),1+h*j/nc,1+h*(j+1)/nc,br);
    Row all{};
    for(int j=0;j<nc;j++){
        jobs[j].join();
        output("piece",parts[j]);
        for(int i=0;i<25;i++) all[i]+=parts[j][i];
    }
    // The negative half contributes exactly the same sum and cancels /2.
    std::cout<<"coset "<<br<<" inputs "<<100*h<<"\n";
    output("teich",all);
}

