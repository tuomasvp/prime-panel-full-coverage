// Exhaustive prime-panel law for h = 4,5,6,7. C++17 with GMP.
// Prefixes are unordered, since the functions F_k are invariant under row order.
// Columns are represented by bit masks on the prime pool (at most 64 here).
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using U = uint64_t;
const int MAX_T=630, MAX_N=128, MAX_H=7;
int h,n,P,T;
vector<int> pool,cols;
array<U,MAX_T> table;
mpz_class weights[MAX_H+1][2][MAX_T+1];
struct Totals {
    U hist[MAX_N+1]={};
    U seen[MAX_H+1]={};
    mpz_class sums[MAX_H+1][2];
    void merge(const Totals &src) {
        for(int i=0;i<=n;++i) hist[i]+=src.hist[i];
        for(int k=1;k<=h;++k) {
            seen[k]+=src.seen[k];
            for(int s=0;s<2;++s) sums[k][s]+=src.sums[k][s];
        }
    }
};

bool prime(int x) {
    for(int t=2;t*t<=x;++t) if(x%t==0) return false;
    return x>1;
}
bool negative(int x,int p) {
    int a=1,b=x%p;
    for(int e=(p-1)/2;e;e>>=1) {
        if(e&1) a=a*b%p;
        b=b*b%p;
    }
    assert(a==1||a==p-1);
    return a!=1;
}
void make_table() {
    int Y=h*h*h;
    T=int(n*log((long double)n));
    assert(T<=MAX_T);
    for(int p=Y+1;p<=2*Y;++p) if(prime(p)) pool.push_back(p);
    P=pool.size();
    assert(P<64);
    for(int e=17;int(cols.size())<T;e+=32) if((e<=Y||e>2*Y)&&prime(e)) cols.push_back(e);
    for(int j=0;j<T;++j) for(int i=0;i<P;++i) table[j]|=U(negative(cols[j],pool[i]))<<i;
    // Inclusion-exclusion. Each weight equals 2^(q+k*t) H_q(t;s2/2).
    for(int k=1;k<=h;++k) for(int s2=0;s2<=1;++s2) {
        int q=1<<k;
        for(int i=0;i<=q;++i) {
            mpz_class coeff;
            mpz_bin_uiui(coeff.get_mpz_t(),q,i);
            coeff<<=(s2==0?q:q-i);
            if(i%2) coeff=-coeff;
            for(int t=0;t<=T;++t) {
                weights[k][s2][t]+=coeff;
                coeff*=q-i;
            }
        }
        for(int t=0;t<=T;++t) assert(weights[k][s2][t]>=0);
    }
}
inline void score(int k,const int* sizes,Totals& ans) {
    ++ans.seen[k];
    for(int s=0;s<=1;++s) {
        mpz_class v=1;
        for(int i=0;i<(n>>k);++i) {
            const auto &w=weights[k][s][sizes[i]];
            if(k==1&&sizes[i]<=60) {
                const auto f=w.get_ui();
                if(!f) {v=0; break;}
                v*=f;
            } else v*=w;
        }
        ans.sums[k][s]+=v;
    }
}
inline void record(U bits,unsigned char *holes) {
    while(bits) {
        int j=__builtin_ctzll(bits);
        ++holes[j];
        bits&=bits-1;
    }
}
void descend(int d,int first,const U* ordered,const int* sizes,Totals& ans) {
    int k=h-d;
    score(k,sizes,ans);
    if(k==2) {
        // Test a penultimate row i and all j>i together. A 6-row cell
        // misses the negative child at j when every column has bit 0,
        // and misses the positive child when every column has bit 1.
        for(int i=first;i<P;++i) {
            U candidates=((U(1)<<P)-1)&(~U(0)<<(i+1));
            unsigned char holes[64]={};
            int split[MAX_N], pos=0;
            for(int y=0;y<(1<<d);++y) {
                int end=pos+sizes[y],ones=0;
                U all_one0=candidates,all_one1=candidates,all_zero0=candidates,all_zero1=candidates;
                for(;pos<end;++pos) {
                    U x=ordered[pos], sign=(x>>i)&1, mask=U(0)-sign;
                    ones+=int(sign);
                    all_one0&=x|mask;
                    all_zero0&=~x|mask;
                    all_one1&=x|~mask;
                    all_zero1&=~x|~mask;
                }
                split[2*y]=sizes[y]-ones;
                split[2*y+1]=ones;
                record(all_one0,holes); record(all_zero0,holes);
                record(all_one1,holes); record(all_zero1,holes);
            }
            score(1,split,ans);
            for(int j=i+1;j<P;++j) ++ans.hist[holes[j]];
        }
        return;
    }
    auto child=[&](int i,Totals& local) {
        U next[MAX_T];
        int split[MAX_N],pos=0;
        for(int y=0;y<(1<<d);++y) {
            int start=pos,end=start+sizes[y],left=start,right=end;
            for(;pos<end;++pos) {
                U x=ordered[pos];
                if((x>>i)&1) next[--right]=x;
                else next[left++]=x;
            }
            split[2*y]=left-start;
            split[2*y+1]=end-right;
        }
        descend(d+1,i+1,next,split,local);
    };
    if(d==0) {
        #pragma omp parallel for schedule(dynamic,1)
        for(int i=first;i<P;++i) {
            Totals local;
            child(i,local);
            #pragma omp critical
            ans.merge(local);
        }
    } else for(int i=first;i<P;++i) child(i,ans);
}
int main(int argc,char** argv) {
    h=argc==2?atoi(argv[1]):7;
    if(h<4||h>7||sizeof(unsigned long)<8) return 2;
    n=1<<h;
    make_table();
    Totals ans;
    descend(0,0,table.data(),&T,ans);
    cout<<"panel "<<h<<" "<<P<<" "<<T<<" "<<cols.back()<<"\n";
    for(int u=0;u<=n;++u) if(ans.hist[u]) cout<<"holes "<<u<<" "<<ans.hist[u]<<"\n";
    for(int k=1;k<=h;++k) cout<<"level "<<k<<" "<<ans.seen[k]<<" "<<ans.sums[k][0]<<" "<<ans.sums[k][1]<<"\n";
}
