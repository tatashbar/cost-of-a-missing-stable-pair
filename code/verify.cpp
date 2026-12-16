// Second upper-bound program: completion dominance in height layers (Appendix A of the paper).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <unordered_map>
#include <vector>
using namespace std;
int card(int m) {return __builtin_popcount(m);}
using Byte = uint8_t;
struct Row {Byte m,n,c;};
using Rows = vector<Row>;
struct State {
 int total;
 Rows filter;
};
using Table = unordered_map<uint64_t,vector<State>>;
Table level[57];
struct Action {
 int units;
 unsigned groups;
 Byte forced[256],allowed[256],added[256],maxBefore[256], opt[16], add[16];
};
vector<Action> cache[4096];
int cap(int m){int p=card(m);return p*(p-1);}
int labels[8];
int fp;
void make_actions(int code,int used,vector<int>&next,int smallest) {
 if(!next.empty()){
   auto &v=cache[code];v.emplace_back();auto &e=v.back();
   e.units=card(used);
   vector<int> blocks=next;
   // Untouched men keep their original bucket, in original order.
   for(int i=0;i<8;){
     int j=i+1;while(j<8&&labels[j]==labels[i])++j;
     int mask=((1<<j)-(1<<i))&~used;if(mask)blocks.push_back(mask);
     i=j;
   }
   int g=0,at=0,perm[8]={};
   for(int b:blocks) {
      g|=1<<at;
      for(int p=0;p<8;p++)if(b>>p&1)perm[p]=1<<at++;
   }
   assert(at==8);e.groups=g+(e.units<<8);
   int image[256]={};
   for(int m=1;m<256;m++)image[m]=image[m&(m-1)]|perm[__builtin_ctz(m)];
   for(int j=0;j<(1<<next.size());j++){
     int y=0;for(int k=0;k<(int)next.size();k++)if(j>>k&1)y|=next[k];
     e.opt[j]=image[y];e.add[j]=card(y);
   }
   // For each old filter support, all touched events are forced into the filter.
   for(int m=0;m<256;m++){
     int req=0,free=0,inside=0;
     for(int k=0;k<(int)next.size();k++){
        if(m&next[k])req|=next[k];else free|=1<<k;
        if(!(next[k]&~m))inside+=card(next[k]);
     }
     e.forced[m]=image[req|m];e.allowed[m]=free;e.added[m]=card(req);
     // Max prior changes if every contained event joins the old filter.
     int t=cap(m)-inside;
     if(card(m)==3&&inside==2)t=3;
     e.maxBefore[m]=card(m)>4?255:t;
   }
 }
 for(int m=1;m<256;m++){
    if((used&m)||!(fp&m)||card(m)<2)continue;
    int value=0;
    for(int j=0;j<8;j++)if(m>>j&1)value+=1<<(3*labels[j]);
    if(value<smallest)continue;
    // Pick the lowest unused entries of each bucket in order.
    if((m>>1)&~(m|used)&~(code>>1)&127)continue;
    next.push_back(m);make_actions(code,used|m,next,value);next.pop_back();
 }
}
const vector<Action>& actions(int code){
 if(cache[code].empty()){
   fp=(1<<(code>>8))-1;
   int cur=-1;for(int i=0;i<8;i++){cur+=(code>>i)&1;labels[i]=cur;}
   vector<int> nothing;
   make_actions(code,0,nothing,0);
 }
 return cache[code];
}
// Group by frontier, bucket structure and exact masks <=4 and counts on <=3.
uint64_t fingerprint(int code,const Rows&r){
 // Gather a stable coarse hash; equality checked inside dominates when keys collide.
 uint64_t u=0;
 for(auto t:r)if(card(t.m)<=4)u=1979*u+17*t.m+(card(t.m)<4?t.n:0);
 return (u<<12)+code;
}
int factor[9]={0,0,0,0,9,2,1,0,0};
bool dominates(const State &a,const State &b){
 int slack=a.total-b.total;
 if(slack<0)return false;
 unsigned i=0,j=0;
 for(;j<b.filter.size();j++){
   auto q=b.filter[j];
   int p=card(q.m);
   while(i<a.filter.size()&&a.filter[i].m<q.m) {
     if(card(a.filter[i].m)<=4)return false;
     ++i;
   }
   bool both=i<a.filter.size()&&a.filter[i].m==q.m;
   if(p<=4&&(!both||a.filter[i].c>q.c))return false;
   int loss=q.n-(both?a.filter[i].n:0);
   if(p<4&&loss>0)return false;
   if(loss>0){slack-=loss*factor[p];if(slack<0)return false;}
   if(both)++i;
 }
 while(i<a.filter.size())if(card(a.filter[i++].m)<=4)return false;
 return true;
}
void store(int cost,int code,const State &s) {
 auto &group=level[cost][fingerprint(code,s.filter)];
 for(unsigned z=0;z<group.size();){
   if(dominates(group[z],s))return;
   if(dominates(s,group[z])){swap(group.back(),group[z]);group.pop_back();}
   else ++z;
 }
 group.push_back(s);
}
uint64_t trans;
int sizes[256],loads[256];
int order[256];
State tmp;
void step(int cost,const State &s,const Action&e){
 int n=0,v=s.total;
 for(auto r:s.filter){
   int t=r.m;
   if(r.c>e.maxBefore[t])goto done;
   int free=e.allowed[t];
   v+=r.n*((1<<card(free))-1);
   int base=e.forced[t];
   for(int j=free;;j=(j-1)&free){
     int m=base|e.opt[j],p=card(m);
     if(p<=6){
       int c=p>4?0:r.c+e.added[t]+e.add[j];
       if(c>p*(p-1))goto done;
       if(sizes[m]==0)order[n++]=m;
       sizes[m]+=r.n;loads[m]=max(loads[m],c);
     }
     if(!j)break;
   }
 }
 sort(order,order+n);tmp.filter.clear();
 for(int i=0;i<n;i++){
   int m=order[i];assert(sizes[m]<256);
   tmp.filter.push_back({(Byte)m,(Byte)sizes[m],(Byte)loads[m]});
 }
 tmp.total=v;store(cost+e.units,e.groups,tmp);
 done:
 for(int i=0;i<n;i++)loads[order[i]]=sizes[order[i]]=0;
}
int main(){
 store(0,1+8*256,{1,{{0,1,0}}});
 int best=0;
 for(int t=0;t<=56;t++){
   int mx=0,k=0;trans=0;
   for(auto &it:level[t]){
      int code=it.first&4095;
      auto &ops=actions(code);
      for(const State &s:it.second){
        k++;mx=max(mx,s.total);
        for(const Action&e:ops)if(t+e.units<=56){trans++;step(t,s,e);}
      }
   }
   best=max(best,mx);
   fprintf(stderr,"%2d %d %d %lu %.2f\n",t,mx,k,trans,double(clock())/CLOCKS_PER_SEC);
   Table().swap(level[t]);
 }
 printf("Max %d\n",best);
}
