// Exact test of the paths written by layers.cpp (read from standard input).
// For each path it checks the group codes and the layer rules, recounts the ideals by counting antichains, and
// decides whether the path comes from a genuine history: before each layer it tries every permutation of the men
// within the groups of equal latest event and every cyclic order of every event, and keeps the matrices
// A(i,j) = [man i has met the woman now held by man j] of all assignments in which no man receives a woman he has
// met. A path is genuine if some matrix survives; then the matrix has 8 + cost ones. Output: the genuine paths
// (lines "real ...") and, for each value, cost and flag "all layers are four swaps", the numbers of paths and of
// genuine paths.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using M=uint64_t;
int bit(int p){return __builtin_ctz(p);}
struct Layer{
 vector<int> edge;
 int perm;
};
vector<int> vtx(int mask){
 vector<int> L;for(int i=0;i<8;i++)if(mask&(1<<i))L.push_back(i);return L;
}
M one(int i,int j){return M(1)<<(i*8+j);}
using Labels=array<int,8>;
vector<Labels> reorders[256];
void make(int part){
 if(!reorders[part].empty())return;
 Labels pi; iota(pi.begin(),pi.end(),0);
 auto rec=[&](auto self,int lo,int next)->void{
  if(!next){reorders[part].push_back(pi);return;}
  int hi=bit(next)+1;
  do{self(self,hi,next&(next-1));}while(next_permutation(pi.begin()+lo,pi.begin()+hi));
 };
 rec(rec,0,part);
}
const auto base=[](){M B=0;for(int i=0;i<8;i++)B|=one(i,i);return B;}();
vector<M> step(vector<M> states,Layer L){
 auto [edges,part]=L;
 make(part);
 int left=255;vector<int> out;
 for(int s:edges){
    assert((left&s)==s);left^=s;
    for(int i:vtx(s))out.push_back(i);
 }
 for(int i:vtx(left))out.push_back(i);
 vector<Labels> cycles;
 Labels p; iota(p.begin(),p.end(),0);
 auto orient=[&](auto self,int at)->void{
  if(at==(int)edges.size()){cycles.push_back(p);return;}
  vector<int> v=vtx(edges[at]);
  do{
    for(int j=0;j<(int)v.size();j++)p[v[j]]=v[(j+1)%v.size()];
    self(self,at+1);
  }while(next_permutation(v.begin()+1,v.end()));
 };
 orient(orient,0);
 vector<M> next;
 for(auto &pi:reorders[part]){
    for(auto &q:cycles){
     M forbid=0;
     for(int a:vtx(left^255))forbid|=one(pi[a],pi[q[a]]);
     for(auto x:states)if(!(x&forbid)){
        M z=base;
        for(int i=0;i<8;i++)for(int j=0;j<8;j++)
          if(x&one(pi[out[i]],pi[q[out[j]]]))z|=one(i,j);
        next.push_back(z);
     }
    }
    if(states.size()==1&&states[0]==base)break; // initial layer only
 }
 sort(next.begin(),next.end());next.erase(unique(next.begin(),next.end()),next.end());
 return next;
}
// Decode emitted masks and independently count antichains by recursion.
int antichains(vector<int> &down,int m){
 if(!m)return 1;
 int j=31-__builtin_clz(m);
 return antichains(down,m^(1<<j))+antichains(down,m&~down[j]);
}
int main(){
 string s;map<pair<int,int>,int> cnt,real;
 int total=0;
 while(getline(cin,s)){
  stringstream ss(s);int J;
  ss>>J;
  int id=2176,cost=0;
  int tail[8]={};vector<int> down;
  bool perfect=true;
  vector<M> v={base};
  string part;
  while(ss>>part){
      replace(part.begin(),part.end(),',',' ');
      stringstream z(part);
      int g,a;z>>g;
      Layer l;l.perm=g&255;
      while(z>>a)l.edge.push_back(a);
      assert(g==id);
      int t=0,newid=0,rem=255,newtail[8]={};
      auto group=[&](int e,int val){
        for(int i:vtx(e))newtail[t++]=val?val:tail[i];
        if(e)newid|=1<<(t-1);
      };
      for(int e:l.edge){
         assert((rem&e)==e && __builtin_popcount(e)>=2 && (e&((1<<(g>>8))-1)));
         int p=1<<down.size();
         for(int j:vtx(e))p|=tail[j];
         group(e,p);down.push_back(p);
         rem^=e;
      }
      newid|=t<<8;
      cost+=t;assert(cost<=56);
      for(int mask=g&255,i=0;mask;mask&=mask-1){
         int h=(2*(mask&-mask))-1;
         group(rem&(i^h),0);i=h;
      }
      assert(t==8);id=newid;
      copy(newtail,newtail+8,tail);
      perfect&=l.edge.size()==4;
      if(!v.empty())v=step(v,l);
  }
  assert(cost>=54);
  assert(antichains(down,(1<<down.size())-1)==J);
  cnt[{J,2*cost+perfect}]++;total++;
  if(v.size()){
    for(auto B:v)assert(__builtin_popcountll(B)==8+cost);
    real[{J,2*cost+perfect}]++;
    cout<<"real "<<s<<endl;
  }
 }
 cout<<"paths "<<total<<endl;for(auto [u,n]:cnt)cout<<u.first<<" cost "<<u.second/2<<" perfect "<<u.second%2<<" paths "<<n<<" physical "<<real[u]<<endl;
}
