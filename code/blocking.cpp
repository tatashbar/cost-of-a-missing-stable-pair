// Input consists only of preference lists. Enumerate perfect matchings by
// excluding exactly the assignments that repeat a partner or create a block.
// A bit in domains[i] denotes an available woman for man i.
#include <array>
#include <cassert>
#include <bit>
#include <cstdint>
#include <iostream>
#include <string>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using Mask=unsigned;
using Domains=array<Mask,16>;
int n,rm[16][16],rw[16][16];
Domains compatible[16][16],seen;
long long visit(Mask remaining,const Domains& domains) {
    if(!remaining)return 1;
    int i=-1,best=n+1;
    for(Mask bits=remaining;bits;bits&=bits-1){
        int j=countr_zero(bits),a=popcount(domains[j]);
        if(!a)return 0;
        if(a<best){best=a;i=j;}
    }
    long long total=0;
    for(Mask bits=domains[i];bits;bits&=bits-1) {
        int w=countr_zero(bits);
        Domains next{};
        for(int j=0;j<n;j++)next[j]=domains[j]&compatible[i][w][j];
        long long x=visit(remaining^(1u<<i),next);
        if(x)seen[i]|=1u<<w;
        total+=x;
    }
    return total;
}
int main(){
    string name;
    while(cin>>name>>n){
        assert(n>0&&n<=16);
        for(auto rank:{rm,rw})for(int i=0;i<n;i++){
            Mask used=0;
            for(int r=0;r<n;r++){
                int w;cin>>w;assert(cin&&w>=0&&w<n&&!(used>>w&1));
                used|=1u<<w;rank[i][w]=r;
            }
        }
        for(int i=0;i<n;i++)for(int w=0;w<n;w++)for(int j=0;j<n;j++){
            auto& mask=compatible[i][w][j];mask=0;
            for(int v=0;v<n;v++){
                if(v==w||i==j)continue;
                if(rm[i][v]<rm[i][w]&&rw[v][i]<rw[v][j])continue;
                if(rm[j][w]<rm[j][v]&&rw[w][j]<rw[w][i])continue;
                mask|=1u<<v;
            }
        }
        seen.fill(0);Domains d;Mask full=(1u<<n)-1;d.fill(full);
        long long count=visit(full,d);
        int pairs=0;for(auto row:seen)pairs+=popcount(row);
        cout<<name<<" stable_matchings "<<count<<" stable_pairs "<<pairs<<" missing";
        for(int i=0;i<n;i++)for(int w=0;w<n;w++)if(!(seen[i]>>w&1))cout<<" ("<<i<<","<<w<<")";
        cout<<endl;
    }
}
