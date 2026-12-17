// Exhaustive tests of two preference results. No input files.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error Assertions are required
#endif
using namespace std;
using P=array<int,4>;
using U=unsigned;
struct Row { P rank; U dem,edges; };
vector<Row> rows[8];
Row selected[8];
vector<P> matchings;
U used[24],original;
int seen[16], peak[16],small[5],prescribed;
// At four the two masks spanning a coset are 1 and 3.
bool admissible(U H){
    if(!H)return true;
    int q=-1,first=-1;
    if(popcount(H)>2)return false;
    for(;H;H&=H-1){
        int t=countr_zero(H),i=t/4,r=i^(t%4);
        if(r!=1 && r!=2)return false;
        if(first<0){first=i;q=r;}
        else if(q!=r || (i^first)==2)return false;
    }
    return true;
}
U stable(){
    U good=0;
    for(int k=0;k<24;++k){
        P const &p=matchings[k];
        P inv;
        for(int i=0;i<4;++i)inv[p[i]]=i;
        bool ok=true;
        for(int i=0;i<4 && ok;++i)for(int j=0;j<4;++j)
            if(selected[i].rank[j]<selected[i].rank[p[i]] &&
               selected[4+j].rank[i]<selected[4+j].rank[inv[j]]){
                ok=false;break;
            }
        good|=U(ok)<<k;
    }
    return good;
}
void walk(int i,U mask,U edges,bool fixed){
    if(i<8){
        for(auto &a:rows[i]){
            U d=mask|a.dem;
            if(fixed ? (i<4 && d!=0) : ((d & (d>>1))!=0))continue;
            selected[i]=a;walk(i+1,d,edges|a.edges,fixed);
        }
        return;
    }
    U s=stable(),holes=65535;
    for(U u=s;u;u&=u-1)holes&=~used[countr_zero(u)];
    assert(s);
    if(fixed){
        if(admissible(holes) || admissible(edges)){
            // With no consecutive marked values every marked entry
            // sits below its immediate successor in the original list.
            assert(holes==edges);
            ++prescribed;
        }
        int h=popcount(holes);
        ++small[min(h,4)];
        if(h<=3){
            U expected=0;
            for(int k=0;k<24;++k)
                if(!(holes&used[k]))expected|=original&(1u<<k);
            assert(expected==s);
            assert(!h || popcount(s)<=8);
            if(h==1)assert(popcount(s)==7);
        }
    } else {
        assert((edges&holes)==edges);
        assert(mask ? popcount(s)<=8 : popcount(s)==10);
        ++seen[mask];
        peak[mask]=max(peak[mask],popcount(s));
    }
}
int main(){
    P p={0,1,2,3};
    do{
        int k=matchings.size();
        matchings.push_back(p);
        for(int i=0;i<4;++i)used[k]|=1u<<(4*i+p[i]);
        for(int a=0;a<8;++a){
            Row row{};
            for(int j=0;j<4;++j){
                int x=a%4, y=p[j], z=x^y;
                row.rank[y]=j;
                for(int q=0;q<j;++q)if(a<4 ? (x^p[q])>z : (x^p[q])<z){
                    row.dem|=1u<<z;
                    row.edges|=1u<<(a<4 ? 4*x+y : 4*y+x);
                }
            }
            rows[a].push_back(row);
            if(!row.dem)selected[a]=row;
        }
    }while(next_permutation(p.begin(),p.end()));
    original=stable();assert(popcount(original)==10);
    walk(0,0,0,true);walk(0,0,0,false);
    int nt=0,mt=0;
    for(int i=0;i<5;i++){printf("fixed men, holes %d%s profiles %d\n",i,i==4?"+":"",small[i]);nt+=small[i];}
    for(int i=0;i<16;i++)if(seen[i]){
        printf("nonconsecutive, mask %d profiles %d max %d\n",i,seen[i],peak[i]);
        mt+=seen[i];
    }
    assert(nt==24*24*24*24);
    printf("prescribed profiles %d\n",prescribed);
    printf("verified %d fixed-side and %d nonconsecutive profiles\n",nt,mt);
}
