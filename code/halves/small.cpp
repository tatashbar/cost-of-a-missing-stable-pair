// Enumerate genuine minimal suffixes. Run prefix.cpp first to create w8.
// g++ -std=c++20 -O3 small.cpp -o small
#ifdef NDEBUG
#error This program requires assertions.
#endif
#include<bits/stdc++.h>
using namespace std;
int bit[256],upper=15;
struct Op{int x,b;};
vector<Op> hist;
unsigned long long counts[25],minim[25];
void accept(int n,int cost);

using Arr=array<int,8>;
// Labels of partners may be normalized at the beginning of the suffix.
// On a departure, the occupant written to x is a dummy and never read.
struct Track{
 Arr occupant{0,1,2,3,4,5,6,7};
 Arr seen{1,2,4,8,16,32,64,128};
 bool step(int x, const vector<int>&v, int skip=-1){
  int w=-1;
  for(int b:v)if(b!=skip)w=b;
  int c=occupant[w];
  for(int b:v)if(b!=skip){
    swap(c,occupant[b]);
    if(x==(1<<b))continue;
    int u=1<<occupant[b];
    if(seen[b]&u)return false;
    seen[b]|=u;
  }
  return true;
 }
};
vector<int> orient[16];
// Try deleting a single participation. A singleton departure is
// omitted. Reject if an admissible smaller word has been found.

// Current directed history. Each single deletion which so far keeps
// the history genuine and all internal cycles activated is retained.
struct Alt{Track track;int touched;};
Alt saved[16][16];
int nr[16];
// For the current partner of each active man, ask whether each active
// man who saw this partner in the alternative also saw the corresponding
// partner in the original. This ensures all future no-return constraints.
inline bool continuation(const Track &v,const Track&w,int live){
 for(int j=live;j;j&=j-1){
  int t=__builtin_ctz(j),a=v.occupant[t],b=w.occupant[t];
  for(int z=live;z;z&=z-1){
   int i=__builtin_ctz(z);
   if((w.seen[i]>>b&1)&&!(v.seen[i]>>a&1))return false;
  }
 }
 return true;
}

void original(int n,int active,int nc,int cost,Track v,int debt){
 if(cost+2*max(0,3-nc)>upper)return;
 if(cost>=7&&nc>=3&&!hist.back().x){
  ++counts[cost];assert(n>=5);if(!nr[hist.size()]){++minim[cost];accept(n,cost);}
 }
 if(cost>=upper-1||cost+2*bit[debt]>upper)return;
 for(int h=active;;h=(h-1)&active){
  for(int j=0;j<=8-n;j++){
   int f=((1<<j)-1)<<n,B=h|f;
   if(bit[B]<2||cost+bit[B]>upper+1)continue;
   auto emit=[&](int x){
    if(!x&&(!h||cost+bit[B]>upper))return; if((h&debt)&&(x||bit[h]!=1))return;
    if(x&&(f&x)&&x!=(f&-f))return;
    if(x&&cost+bit[B]+1>upper)return;
    int starter=x?x:B&-B;
    auto&r=orient[hist.size()];r.clear();r.push_back(__builtin_ctz(starter));
    for(int b=B^starter;b;b&=b-1)r.push_back(__builtin_ctz(b));
    do{

      int prev=-1;bool ok=true;for(int t:r)if(t>=n){if(t<prev)ok=false;prev=t;}
      if(!ok)continue;
      Track w=v;if(!w.step(x,r))continue;
      int k=hist.size(),u=k+1,c=cost+bit[B]-!!x;

      int hot=(active|f)^x,nd=debt&~h,live=hot|((255<< (n+j))&255);
      int total=0;bool skip=false;
      auto add=[&](Track t,int used,int del){
        if(!t.step(x,r,del))return;
        int missing=hot&~used;
        if(c>=upper-1){skip=true;return;}
        if(continuation(w,t,live)){
         if(!missing){skip=true;return;}
         if(bit[missing]==1)nd|=missing;
        }
        assert(total<16 && u<16);saved[u][total++]={t,used};
      };
      for(int l=0;l<nr[k]&&!skip;l++){
       auto &z=saved[k][l];if(!x&&!(z.touched&B))continue;
       add(z.track,(z.touched|B)^x,-1);
      }
      if(x||bit[B]>=3)for(int a:r)if(x!=(1<<a)){
        int F=B^(1<<a);
        if(!x&&!(active&F))continue;
        add(v,(active|F)^x,a);if(skip)break;
      }
      if(skip||c+2*bit[nd]>upper)continue;
      nr[u]=total;
      hist.push_back({x,B});original(n+j,(active|f)^x,nc+(!x),cost+bit[B]-(x!=0),w,nd);hist.pop_back();
    }while(next_permutation(r.begin()+1,r.end()));
   };
   for(int k=B;k;k&=k-1)emit(k&-k);
   emit(0);
  }
  if(!h)break;
 }
}
using Row=array<int,256>;
int off[10]={0,1,9,37,93,163,219,247,255,256};
Row sorted(Row v){Row w;int z[9];copy_n(off,9,z);for(int i=0;i<256;i++)w[z[bit[i]]++]=v[i];for(int k=0;k<9;k++)sort(w.begin()+off[k],w.begin()+off[k+1],greater<int>());return w;}
int m[]={1,1,2,3,10,20,48,96,268};
int b[9][9];
// Twice the sorted scalar bound including V^2, minus twice 87,416.
int score(Row&v){
 int t=0;
 for(int i=off[4];i<off[5];i++)t+=v[i]*v[i]*v[i]*v[i];
 for(int i=off[5];i<off[9];i++)t+=2*v[i]*v[i];
 int best=0;
 int T[4][3]={{4,24,0},{3,19,2},{2,18,4},{1,21,6}};
 for(auto&x:T){
   int q=0;for(int i=0;i<x[0];i++)q+=3*v[219+i]*v[219+i];
   for(int i=0;i<x[1];i++)q+=(i<x[2]?8:3)*v[163+i]*v[163+i];
   best=max(best,q);
 }
 return t+2*best-174832;
}
Row ma[26]; vector<Row> got,actual;vector<int> siblings;vector<int> lhs;
// Each node bounds its descendants coordinatewise. Equal sorted
// vectors share a leaf with a linked list of all underlying raw rows.
struct Node{Row mx;int l,r,i;};vector<Node> tr;
int rt[25];
int build(int a,int b,vector<int>&idx){
 if(a>=b)return -1;
 int pos=tr.size();tr.emplace_back();
 Row lo;lo.fill(INT_MAX);auto &cur=tr.back();cur.mx.fill(0);
 for(int k=a;k<b;k++)for(int j=0;j<256;j++){
  int v=got[idx[k]][j];assert(v>0);lo[j]=min(lo[j],v);cur.mx[j]=max(cur.mx[j],v);
 }
 int split=0,s=0;
 for(int j=0;j<256;j++)if(int r=(cur.mx[j]-lo[j])*1000/cur.mx[j];r>s)split=j,s=r;
 if(s==0){cur.i=idx[a];for(int i=a+1;i<b;i++)siblings[idx[i-1]]=idx[i];cur.l=cur.r=-1;return pos;}
 int ch=(cur.mx[split]+lo[split])/2;
 int c=partition(idx.begin()+a,idx.begin()+b,[&](int i){return got[i][split]<=ch;})-idx.begin();
 assert(a<c&&c<b);
 int l=build(a,c,idx),r=build(c,b,idx);tr[pos].l=l;tr[pos].r=r;tr[pos].i=-1;return pos;
}
void trees(){
 for(int t=8;t<=24;t++){vector<int> ids;for(int i=0;i<(int)got.size();i++)if(lhs[i]==t)ids.push_back(i);rt[t]=build(0,ids.size(),ids);}
 cout<<"tree nodes "<<tr.size()<<endl;
}

void get(){
 for(int i=0;i<=8;i++)for(int j=0;j<=i;j++)b[i][j]=j==0||j==i?1:b[i-1][j]+b[i-1][j-1];
 FILE*f=fopen("w8","rb");assert(f);unsigned char buf[260];
 while(fread(buf,260,1,f)){
  assert(buf[0]>=32&&buf[0]<=48&&!buf[3]);Row v;copy_n(buf+4,256,v.begin());auto w=sorted(v);got.push_back(w);actual.push_back(v);siblings.push_back(-1);lhs.push_back(56-buf[0]);
  for(int i=0;i<256;i++)ma[56-buf[0]][i]=max(ma[56-buf[0]][i],w[i]);
 }
 assert(feof(f)&&!ferror(f)&&got.size()==381647);fclose(f);
 for(int c=23;c>0;c--)for(int i=0;i<256;i++)ma[c][i]=max(ma[c][i],ma[c+1][i]);
}
using Sig=vector<vector<int>>;

int distinct[26], detailed[26], worst[26];
long long trials[26];

map<Sig,vector<int>> seen[26];
long long placements[26];
// Check every ordered injection of the touched labels.
int check(int n,int cost,const vector<int>& failures){
 int worst=-9999999;
 for(int root:failures)for(int j=root;j>=0;j=siblings[j]){
  int map[8];iota(map,map+8,0);
  auto rec=[&](auto&& self,int d)->void{
   if(d<n){
    for(int i=d;i<8;i++){swap(map[i],map[d]);self(self,d+1);swap(map[i],map[d]);}
    return;
   }
   ++placements[cost];
   Row image=actual[j];
   for(auto [x,B]:hist){
    int z=x?1<<map[__builtin_ctz(x)]:0,a=0;
    for(int r=B;r;r&=r-1)a|=1<<map[__builtin_ctz(r)];
    for(int i=255;i>=0;i--)image[i]=((a&i)==a?image[i]:0)+((i&z)?0:image[i&~a]);
   }
   Row w{};int pos[9];copy_n(off,9,pos);
   for(int i=0;i<256;i++)if(bit[i]>=4){image[i]=min(m[bit[i]],image[i]);w[pos[bit[i]]++]=image[i];}
   sort(w.begin()+163,w.begin()+219,greater<int>());sort(w.begin()+219,w.begin()+247,greater<int>());
   int r=score(w);
   if(r>0){cerr<<"failure "<<r<<endl;exit(2);}
   worst=max(worst,r);
  };
  rec(rec,0);
 }
 return worst;
}

// The signature records input cardinalities with multiplicity, followed
// by output cardinality, separately for each nonzero touched row.
void accept(int n,int cost){
 int nc=0;for(auto [x,b]:hist)nc+=(!x);if(nc<3)return;
 int t=1<<n;
 vector<vector<int>> y(t);for(int i=0;i<t;i++)y[i].push_back(bit[i]);
 for(auto [x,B]:hist){
  // Descend so a proper submask is still in the previous table.
  for(int i=t-1;i>=0;i--){
   if(!(B&i))continue;
   if((B&i)!=B)y[i].clear();
   if(!(i&x))for(int j:y[i&~B])y[i].push_back(j);
  }
 }
 Sig u;
 for(int i=0;i<t;i++)if(!y[i].empty()){
  auto w=y[i];sort(w.begin(),w.end());w.push_back(bit[i]);u.push_back(w);
 }
 
 sort(u.begin(),u.end());
 auto [it,created]=seen[cost].emplace(u,vector<int>{});auto& bad=it->second;
 if(created){
 ++distinct[cost];
 const int reserve=max(8,cost);

 auto fn=[&](const Row &q){Row z{};int pos[9];copy_n(off,9,pos);
 for(auto&w:u)for(int j=0;j<=8-n;j++){
  int p=w.back()+j;if(p<4)continue;
  // Clip running top sums, carrying the excess into the next slot.
  int carry=0;for(int l=0;l<b[8-n][j];l++){
   int v=0;for(int i=0;i<(int)w.size()-1;i++)v+=q[off[w[i]+j]+l];
   v+=carry;z[pos[p]++]=min(v,m[p]);carry=max(0,v-m[p]);
  }
 }
 for(int k=4;k<9;k++)sort(z.begin()+off[k],z.begin()+off[k+1],greater<int>());
 return score(z);};
 
 int high=fn(ma[reserve]);

 if(high>0){
  ++detailed[cost];high=INT_MIN;
  auto rec=[&](auto&& self,int a)->void{
   if(a<0)return;
   int r=fn(tr[a].mx);++trials[cost];
   if(r<=0||tr[a].l<0){if(r>0)bad.push_back(tr[a].i);else high=max(high,r);return;}
   self(self,tr[a].l);self(self,tr[a].r);
  };
  for(int t=reserve;t<=24;t++)rec(rec,rt[t]);
 }
 worst[cost]=max(worst[cost],high);
 }
 if(!bad.empty()){
  int w=check(n,cost,bad);
  assert(w<=0);
  worst[cost]=max(worst[cost],w);
 }
}
int main(){
 for(int i=0;i<256;i++)bit[i]=__builtin_popcount(i);
 get();trees();fill_n(worst,26,INT_MIN);
 original(0,0,0,0,Track{},0);
 cout<<"cost words minimal signatures detailed tree_tests placements worst"<<endl;
 for(int i=7;i<=upper;i++){
   assert(worst[i]<=0);
   cout<<i<<" "<<counts[i]<<" "<<minim[i]<<" "<<distinct[i]<<" "<<detailed[i]<<" "<<trials[i]<<" "<<placements[i]<<" "<<worst[i]<<endl;
 }
 cout<<"all suffix bounds verified"<<endl;
 return 0;
}
