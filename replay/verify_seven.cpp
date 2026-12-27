// Second computation of the h=7 histogram. Pack columns instead of row primes.
// The Legendre symbol is read from tables of squares. Each path is one subset.
#include <cstdint>
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include <cassert>
using Mask = std::array<uint64_t,10>;
using Histogram = std::array<uint64_t,129>;
using Cells = std::array<Mask,64>;
constexpr int P=56, T=621;
std::array<Mask,P> negative{};
int primes[120000];

void add(int depth, int first, const Cells &c,Histogram &hist) {
    if (depth==6) {
        for(int p=first;p<P;p++) {
            const auto &m=negative[p];
            unsigned holes=0;
            for(int y=0;y<64;y++) {
                uint64_t pos=0,neg=0;
                for(int w=0;w<10;w++) {
                    neg |= c[y][w]&m[w];
                    pos |= c[y][w]&~m[w];
                }
                holes += (pos==0)+(neg==0);
            }
            hist[holes]++;
        }
        return;
    }
    const int count=1<<depth;
    for(int p=first;p<=P-(7-depth);p++) {
        Cells sub;
        for(int j=0;j<count;j++) for(int w=0;w<10;w++) {
            sub[j][w]=c[j][w]&negative[p][w];
            sub[j+count][w]=c[j][w]&~negative[p][w];
        }
        add(depth+1,p+1,sub,hist);
    }
}
int main() {
    std::fill(primes+2,primes+120000,1);
    for(int i=2;i*i<120000;i++) if(primes[i])
        for(int j=i*i;j<120000;j+=i) primes[j]=0;
    std::vector<int> pool,cols;
    for(int i=2;i<120000;i++) if(primes[i]) {
        if(i>343 && i<=686) pool.push_back(i);
        else if(i%32==17) cols.push_back(i);
    }
    assert(pool.size()==P && cols.size()>=T && cols[T-1]==107473);
    Mask all{};
    for(int i=0;i<T;i++) all[i/64]|=uint64_t(1)<<(i%64);
    for(int j=0;j<P;j++) {
        int p=pool[j];
        std::vector<int> squares(p,0);
        for(int x=1;x<p;x++) squares[x*x%p]=1;
        for(int i=0;i<T;i++) if(!squares[cols[i]%p]) negative[j][i/64]|=uint64_t(1)<<(i%64);
    }
    Histogram total{};
    #pragma omp parallel for schedule(dynamic,1)
    for(int first=0;first<=P-7;first++) {
        Histogram local{};
        Cells c;
        for(int w=0;w<10;w++) {
            c[0][w]=negative[first][w];
            c[1][w]=all[w]^negative[first][w];
        }
        add(1,first+1,c,local);
        #pragma omp critical
        for(int i=0;i<=128;i++) total[i]+=local[i];
    }
    uint64_t seen=0;
    for(int i=0;i<=128;i++) if(total[i]) {
        std::cout<<"holes "<<i<<" "<<total[i]<<"\n";
        seen+=total[i];
    }
    assert(seen==231917400);
}
