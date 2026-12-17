// Search for all histories on eight men with at least 248 ideals and cost 54, 55 or 56.
// Forward pass: enumeration of height layers (events of any length, partial layers allowed) with the records of
// the paper (the total V, the multiplicities a(S) of filter supports with |S| <= 6, the largest costs c(S) for
// |S| <= 4), its local tests and a replacement rule: P replaces Q at the same cost, flag and group code if both have
// the same rows of size at most four, c_P <= c_Q on them, a_P >= a_Q on rows of size at most three, and
// V_P - V_Q - sum over 4 <= |S| <= 6 of g(|S|) [a_Q(S) - a_P(S)]_+ >= 0 with g = 9, 2, 1 (the continuation
// bounds of the paper). A flag records whether every layer so far consists of four swaps.
// Backward pass: every record gets the least bound, over all retained records that replace its successor, on the
// number of ideals of a genuine history through it (threshold 248, stopping allowed at costs 54, 55 and 56).
// Replay: from the root along the retained arcs, recomputing the exact record of the prefix without any
// replacement; every prefix of cost 54, 55 or 56 whose exact count is at least 248 is written to paths.txt
// (value, then for each layer the incoming group code and the event masks). Standard output: the counts per cost,
// the backward bounds, the number of visited prefixes and the number of paths per value.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <tuple>
#include <utility>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using B=uint8_t;
int pc(int x){return __builtin_popcount(x);}
int lo(int x){return x&-x;}
struct Row{B mask,num,cost;};
struct Move;
struct Rec{
 unsigned g,def;
 int v,n,k; Row rows[64]{};
 int beta=0;
 vector<tuple<Move*,Rec*,int>> good; unsigned long long ways=0;

};
int caps[256];
struct Move{
 int size,def,next;
 struct Plan{uint16_t start; B amt,extra,det;};
 Plan p[256]; B e[4];
 B data[2048];
};
vector<Move> layerlib[4096];
// Canonical choice of disjoint sets meeting the previous layer.
void make_layers(int G){
 auto &layers=layerlib[G];if(!layers.empty())return;
 int mark=(1<<(G>>8))-1;
 vector<int> groups;
 for(int m=G&255,i=0;m;m-=lo(m)){
   int b=2*lo(m)-1;
   groups.push_back(b^i);i=b;
 }
 int score[256];
 for(int s=0;s<256;s++){
  int v=0;for(int j=(int)groups.size()-1;j>=0;j--)v=8*v+pc(s&groups[j]);
  score[s]=v;
 }
 vector<int> edges;
 auto dfs=[&](auto self,int rem,int prev)->void{
   if(rem!=255){
      int used=rem^255,next=0,t=0;
      B perm[256]={};
      auto relabel=[&](int x){
         if(x){while(x){perm[lo(x)]=1<<t++;x-=lo(x);}next|=1<<(t-1);}
      };
      for(int e:edges)relabel(e);
      for(int a:groups)relabel(a&rem);
      for(int s=1;s<256;s++)perm[s]=perm[s-lo(s)]|perm[lo(s)];
      auto &z=layers.emplace_back();
      for(int j=0;j<4;j++)z.e[j]=j<edges.size()?edges[j]:0;
      z.next=(pc(used)<<8)|next;
      z.def=edges.size()!=4;z.size=pc(used);
      int d=0;
      for(int s=0;s<256;s++){
        int T=s,choices[16]={},l=1,a=0;
        for(int e:edges){
            if((s&e)==e)a+=pc(e);
            if(s&e)T|=e;
            else{for(int j=0;j<l;j++)choices[j+l]=choices[j]|e;l*=2;}
        }
        auto &p=z.p[s];p.extra=l-1;p.det=a;
        p.start=d;p.amt=0;
        for(int j=0;j<l;j++){
            int u=T|choices[j];
            if(pc(u)>6)continue;
            assert(d+2<=2048);
            z.data[d++]=perm[u];z.data[d++]=pc(u&used);
            p.amt++;
        }
      }
   }
   for(int a=rem;a;a=(a-1)&rem){
      if(!(a&mark)||pc(a)<2||score[a]<prev)continue;
      bool ok=true;for(int tg:groups){
         if((a&tg)>0 && (rem&tg&~a) && lo(rem&tg&~a) < (a&tg)){ok=false;break;}
      }
      if(!ok)continue;
      edges.push_back(a);
      self(self,rem^a,score[a]);
      edges.pop_back();
   }
 };
 dfs(dfs,255,0);
}
// Every source filter and admissible optional subset gives one extension.
bool transform(const Rec&r,const Move&z,Rec&o){
 assert(0<r.v && r.v<=10000);
 int val=r.v,used[256];int n=0;
 B a[256]={},c[256]={};
 for(int i=0;i<r.n;i++){
    auto [s,m,k]=r.rows[i];
    auto &p=z.p[s];
    if(i<r.k && (k+p.det>caps[s] || (pc(s)==3&&k==4&&p.det==2)))return false;
    val+=m*p.extra;
    for(int j=p.start;j<p.start+2*p.amt;j+=2){
       int u=z.data[j];
       if(!a[u])used[n++]=u;
       assert(a[u]+m<256);
       a[u]+=m;
       if(pc(u)<=4){
          int d=k+z.data[j+1];
          if(d>caps[u])return false;
          if(d>c[u])c[u]=d;
       }
    }
 }
 o.v=val;o.def=r.def|z.def;o.g=z.next;o.n=n;
 assert(n<=64);
 sort(used,used+n,[](int x,int y){return make_pair(pc(x),x)<make_pair(pc(y),y);});
 int t=0;
 for(int i=0;i<n;i++){
   int s=used[i];
   o.rows[i]={B(s),a[s],c[s]};
   if(pc(s)<=4)t++;
 }
 o.k=t;
 return true;
}
struct H{uint64_t operator()(uint64_t h)const{
 h^=h>>30; h*=0xbf58476d1ce4e5b9ULL; h^=h>>27; h*=0x94d049bb133111ebULL;return h^(h>>31);
}};
uint64_t key(const Rec &x){
 uint64_t h=0;
 for(int i=0;i<x.k;i++)h=h*229+x.rows[i].mask;
 return (h<<15) | (x.g<<2)|x.def;
}
// A nonnegative result is a valid margin against any genuine remainder.
int gain(const Rec &a,const Rec&b){
 assert(a.g==b.g && a.def==b.def);
 if(a.v<b.v||a.k!=b.k)return -1;
 int d=a.v-b.v;
 for(int i=0;i<a.k;i++){
    auto x=a.rows[i],y=b.rows[i];
    if(x.mask!=y.mask||x.cost>y.cost)return -1;
    if(y.num>x.num){
       if(pc(x.mask)<=3)return -1;
       d-=9*(y.num-x.num);
       if(d<0)return -1;
    }
 }
 int j=a.k;
 for(int i=b.k;i<b.n;i++){
   auto y=b.rows[i];int s=y.mask,t=pc(s);
   while(j<a.n&&make_pair(pc(a.rows[j].mask),int(a.rows[j].mask))<make_pair(t,s))j++;
   int m=(j<a.n&&a.rows[j].mask==s)?a.rows[j].num:0;
   if(y.num>m && (d-=(7-t)*(y.num-m))<0)return -1;
 }
 return d;
}
bool wins(const Rec&a,const Rec&b){return gain(a,b)>=0;}
unordered_map<uint64_t,vector<Rec>,H> tbl[57];
void add(int cost,Rec&r){
 auto &bin=tbl[cost][key(r)];
 for(auto &x:bin)if(wins(x,r))return;
 for(int j=int(bin.size())-1;j>=0;j--)if(wins(r,bin[j])){bin[j]=bin.back();bin.pop_back();}
 bin.push_back(r);
}
void back();
int main(){
 for(int s=0;s<256;s++){int p=pc(s);caps[s]=p*(p-1);}
 Rec r{};r.g=(8<<8)|128;r.n=r.k=r.v=1;r.rows[0]={0,1,0};
 add(0,r);
 long long total=0,moves=0;
 for(int cost=0;cost<=56;cost++){
   int best[4]={};
   long long count=0;
   vector<uint64_t> keys;
   for(auto &kv:tbl[cost])keys.push_back(kv.first);
   sort(keys.begin(),keys.end());
   for(auto q:keys)for(auto &x:tbl[cost].at(q)){
      count++;
      best[x.def]=max(best[x.def],x.v);
      if(cost>54)continue;
      make_layers(x.g);
      for(auto &z:layerlib[x.g])if(cost+z.size<=56){
         ++moves;
         Rec t;
         if(transform(x,z,t))add(cost+z.size,t);
      }
   }
   total+=count;
   cout<<cost<<" best "<<best[0]<<" "<<best[1]<<" count "<<count<<" total "<<total<<" moves "<<moves<<endl;
   
 }

 back();
}
constexpr int threshold=248;
// Exact record for true history along surviving paths. Terminal values
// and path descriptors can be checked independently for realizability.
using Arc=pair<int,Move*>;
vector<Arc> path;
map<int,uint64_t> exact;
long long visited=0;
ofstream fout;
void dfs(const Rec &r,Rec &a,int spent,int cost){
    visited++;
    if(cost>=54){
      if(r.v>=threshold) {
        exact[r.v]++;
        fout<<r.v;
        for(auto [g,z]:path){
           fout<<" "<<g;
           for(int i=0;i<4&&z->e[i];i++)fout<<","<<(int)z->e[i];
        }
        fout<<"\n";
      }
      if(cost>=55)return;
    }
    for(auto [z,p,d]:a.good){
      if(p->beta<spent+d+threshold)continue;
      Rec t;
      if(!transform(r,*z,t))continue;
      assert(r.g==a.g && r.def==a.def);
      path.emplace_back(r.g,z);
      dfs(t,*p,spent+d,cost+z->size);
      path.pop_back();
    }
}
void search(Rec&x){
    fout.open("paths.txt");assert(fout);
    dfs(x,x,0,0);
    fout.close();assert(fout);
    cout<<"visits "<<visited<<endl;
    for(auto [w,d]:exact)cout<<"value "<<w<<" paths "<<d<<endl;
}

// After all buckets are closed, choose the strongest backward bound.
void back(){
 bool useful[57][4096]={};
 for(int cost=56;cost>=0;cost--){
   int active=0,best=0,arcs=0;
   for(auto &[q,v]:tbl[cost])for(auto &x:v){
      if(cost>=54){
         if(x.v>=threshold){ x.beta=x.v;x.ways=1;}
      }
      if(cost<55){
         for(auto &z:layerlib[x.g])if(cost+z.size<=56 && useful[cost+z.size][z.next]){
             Rec t;
             if(!transform(x,z,t))continue;
             auto &bin=tbl[cost+z.size].at(key(t));
             int lim=99999,d=0; Rec* p=nullptr;
             for(auto &u:bin){
                int margin=gain(u,t);
                if(margin>=0 && u.beta-margin<lim)lim=u.beta-margin,p=&u,d=margin;
             }
             assert(p);
             if(lim>=threshold){
               x.beta=max(x.beta,lim);
               x.good.emplace_back(&z,p,d);
               x.ways=min(1000000000000000000ULL,x.ways+p->ways);
               ++arcs;
             }
         }
      }
      if(x.beta){useful[cost][x.g]=true;++active;best=max(best,x.beta);}
   }
   cout<<"back "<<cost<<" live "<<active<<" arcs "<<arcs<<" best "<<best<<endl;
 }
 auto &x=tbl[0].begin()->second.front();cout<<"root ways "<<x.ways<<endl;
 search(x);
}
