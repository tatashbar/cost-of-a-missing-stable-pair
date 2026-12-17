// Direct order-four enumeration of locally separated demotions on both sides.
// Compile in C++20 mode with assertions. No input files.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error Assertions are required
#endif
using namespace std;
using P=array<int,4>;
using U=uint32_t;
struct Row { U edges, forbid, values; array<U,4> want; };
vector<Row> rows[8];
Row chosen[8];
U at[4][4]; // matching masks
uint64_t count_type[2][11],count_mask[16];
int peak[16];
U original;

void walk(int a,U edges,U forbid,U values) {
    if(a<8){
        for(const Row &r:rows[a]){
            if(r.edges & forbid)continue;
            chosen[a]=r;
            walk(a+1,edges | r.edges,forbid | r.forbid,values | r.values);
        }
        return;
    }
    U good=(1u<<24)-1;
    for(int i=0;i<4;++i)for(int j=0;j<4;++j)
        good &= ~(chosen[i].want[j] & chosen[4+j].want[i]);
    int s=popcount(good);
    assert(s && (edges ? s<=8 : s==10));
    if(!edges)original=good;
    U forbidden=0;
    bool diagonal=false;
    for(U e=edges;e;e&=e-1){
        int k=countr_zero(e);
        forbidden |= at[k/4][k%4];
        int q=(k/4)^(k%4);
        // Interior diagonals at four have difference 1 XOR 3 = 2.
        if((q==1 || q==2) && (edges & (1u<<(k^10))))diagonal=true;
    }
    assert(!(good & forbidden));
    if(!diagonal)assert(good==(original & ~forbidden));
    ++count_type[(values & (values>>1))!=0][s];
    ++count_mask[values];
    peak[values]=max(peak[values],s);
}
int main() {
    P p{0,1,2,3};
    int k=0;
    do{
        for(int i=0;i<4;++i)at[i][p[i]]|=1u<<k;
        ++k;
    }while(next_permutation(p.begin(),p.end()));
    for(int a=0;a<8;++a)do{
        Row r{};
        int x=a%4;
        for(int j=0;j<4;++j){
            int y=p[j],v=x^y;
            for(int b=j+1;b<4;++b)
                r.want[y] |= a<4 ? at[x][p[b]] : at[p[b]][x];
            for(int b=0;b<j;++b)if(a<4 ? (x^p[b])>v : (x^p[b])<v){
                int i=a<4?x:y, l=a<4?y:x;
                r.edges|=1u<<(4*i+l);
                r.values|=1u<<v;
                for(int q:{v-1,v+1})if(q>=0 && q<4){
                    r.forbid|=1u<<(4*i+(i^q));
                    r.forbid|=1u<<(4*(l^q)+l);
                }
                break;
            }
        }
        if(!(r.edges & r.forbid))rows[a].push_back(r);
    }while(next_permutation(p.begin(),p.end()));
    for(int i=0;i<8;++i)for(auto &r:rows[i])if(!r.edges)swap(r,rows[i][0]);
    walk(0,0,0,0);
    for(int i=0;i<16;++i)
        printf("value mask %d profiles %llu maximum %d\n",i,(unsigned long long)count_mask[i],peak[i]);
    for(int t=0;t<2;++t){
        uint64_t n=0;
        for(auto v:count_type[t])n+=v;
        if(!t)assert(n==728576);
        printf("%s profiles %llu\n",t?"additional":"globally separated",(unsigned long long)n);
    }
}
