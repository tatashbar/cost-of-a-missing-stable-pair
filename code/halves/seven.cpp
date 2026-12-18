// Finite proof of the eight-wire scalar bound and its extension by all
// the reduced suffixes with up to three cycles. Uses the order-eight DP from
// split16.cpp (earlier manuscript) with scalar acceptance in place of
// pairwise acceptance. Compile using g++ -std=c++20 -O3 seven.cpp -o seven
// without -DNDEBUG. No data files required.
#ifdef NDEBUG
#error This program requires assertions.
#endif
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

#include <cstring>
#include <string>
#include <fstream>
int width=8,full=255; using Key=string;
struct Values {uint16_t u[256];};
using Table = unordered_map<Key,Values>;
Table level[57];
struct Plan {Byte dst,num,src[16];};
struct Action {
 vector<Plan> plans; int units;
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
   // For each closed new union D of groups, generate the list of old domains
   // needed in the filter count recurrence. Only large D require envelopes.
   for(int x=1;x<(1<<blocks.size());x++){
     int d=0;for(int j=0;j<int(blocks.size());j++)if(x>>j&1)d|=blocks[j];
     if(card(d)<5 || d>full)continue;
     Plan p{};p.dst=image[d];
     int masks=x&((1<<next.size())-1);
     for(int h=masks;;h=(h-1)&masks){
       int z=d;for(int j=0;j<int(next.size());j++)if(h>>j&1)z^=next[j];
       p.src[p.num++]=z;
       if(!h)break;
     }
     e.plans.push_back(p);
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
 for(int m=1;m<=full;m++){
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


struct Output {
  uint16_t v[256];
  bool operator<(const Output&b)const{return memcmp(v,b.v,sizeof v)<0;}
  bool operator==(const Output&b)const{return memcmp(v,b.v,sizeof v)==0;}
};
int order[256],sizes[256],loads[256];
long long trans;
Key dst;
int nvalid, member[4096][256];
// Keys are two header bytes followed by (positive mask,a,c) triples
// in increasing mask order. Only support sizes <=4 are needed in the key.
// All high components E(D) attaining the same key are merged by maxima.
void store(int t, const Key&key, const Values&v,const Action&e){
 int n=0;
 for(int i=2;i<(int)key.size();i+=3){
   int m=Byte(key[i]),a=Byte(key[i+1]),c=Byte(key[i+2]);
   if(c>e.maxBefore[m])goto done;
   int free=e.allowed[m],base=e.forced[m];
   if(card(base)>4)continue;
   for(int j=free;;j=(j-1)&free){
     int z=base|e.opt[j],p=card(z);
     if(p<=4){
       int k=c+e.added[m]+e.add[j];
       if(k>p*(p-1))goto done;
       if(!sizes[z])order[n++]=z;
       sizes[z]+=a;loads[z]=max(loads[z],k);
     }
     if(!j)break;
   }
 }
 sort(order,order+n);
 dst.resize(2+3*n);dst[0]=e.groups&255;dst[1]=e.groups>>8;
 for(int i=0;i<n;i++){
   int m=order[i];
   assert(sizes[m]<256);
   dst[2+3*i]=m;dst[2+3*i+1]=sizes[m];dst[2+3*i+2]=loads[m];
 }
 {
   auto&u=level[t+e.units][dst];
   ++nvalid;
   for(const auto &p:e.plans){
     int q=0;for(int j=0;j<p.num;j++)q+=v.u[p.src[j]];
     auto &a=u.u[p.dst];
     if(q>a){assert(q<=65535);a=q;}
   }
 }
 done:
 for(int i=0;i<n;i++)loads[order[i]]=sizes[order[i]]=0;
}
void close(int code){
 auto a=member[code];
 if(a[255])return;
 for(int d=1;d<256;d++){
   int i=0,z=0;
   while(i<8){
     int j=i+1;
     while(j<8 && !(code>>j&1))j++;
     int g=(1<<j)-(1<<i);
     if((d&g)==g)z|=g;
     i=j;
   }
   a[d]=z;
 }
}

// Signatures are intentionally coarse. The unsigned 64-bit sum depends
// only on the multiset of contained group sizes and the multiset of
// (mask cardinality,a,c) triples within D. Collisions weaken an upper
// bound and never permit pruning a valid history.
using U=uint64_t;
U mix(U x){
 x += 0x9e3779b97f4a7c15ull;
 x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
 x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
 return x ^ (x >> 31);
}
unordered_map<U,int> limits[9];
int lookup(int n,auto& tab,U h){auto it=tab[n].find(h); return it==tab[n].end()?0:it->second;}

// E(D) is the number of filters with support contained in D. A proper
// subdomain either loses a whole group, or its maximal filter covers it
// and inherits all local small-mask rows and latest groups unchanged.
void finish(int code,const Key&key,Values&v){
 int f[256]={};U z[256]={};
 for(int i=2;i<int(key.size());i+=3){
    int m=Byte(key[i]),a=Byte(key[i+1]),c=Byte(key[i+2]);
    f[m]=a;z[m]=mix((card(m)*256+a)*256+c);
 }
 int gs[8],ng=0;
 for(int i=0;i<width;){
   int j=i+1;while(j<width&&!(code>>j&1))++j;
   int g=(1<<j)-(1<<i);
   gs[ng++]=g;z[g]+=mix(card(g));
   i=j;
 }
 for(int j=1;j<=full;j*=2)for(int i=0;i<=full;++i)if(i&j){
    f[i]+=f[i-j]; z[i]+=z[i-j];
 }
 for(int i=0;i<=full;i++){
    auto d=member[code][i];
    if(d!=i){v.u[i]=v.u[d];continue;}
    int k=card(d);
    if(k<5){assert(f[d]<=65535);v.u[i]=f[d];continue;}
    int q=v.u[d];
    if(k<width){
       int q2=lookup(k,limits,z[d]);
       for(int a=0;a<ng;a++)if(d&gs[a])q2=max(q2,int(v.u[d^gs[a]]));
       q=min(q,q2);
    }
    if(width<8 && d==full){
       int &best=limits[width][z[d]]; best=max(best,q);
    }
    v.u[i]=q;
 }
 
}

int offset[]={0,1,9,37,93,163,219,247,255,256};
// Recompute small-mask transition when a terminal bound needs refinement.
bool hits(const Key&key,const Action&e,const Key&key2){ bool ok=false;
 int n=0;
 for(int i=2;i<(int)key.size();i+=3){
   int m=Byte(key[i]),a=Byte(key[i+1]),c=Byte(key[i+2]);
   if(c>e.maxBefore[m])goto done;
   int free=e.allowed[m],base=e.forced[m];
   if(card(base)>4)continue;
   for(int j=free;;j=(j-1)&free){
     int z=base|e.opt[j],p=card(z);
     if(p<=4){
       int k=c+e.added[m]+e.add[j];
       if(k>p*(p-1))goto done;
       if(!sizes[z])order[n++]=z;
       sizes[z]+=a;loads[z]=max(loads[z],k);
     }
     if(!j)break;
   }
 }

 if(int(key2.size())!=2+3*n)goto done;
 for(int i=2;i<(int)key2.size();i+=3){
   int m=Byte(key2[i]);
   if(sizes[m]!=Byte(key2[i+1]) || loads[m]!=Byte(key2[i+2]))goto done;
 }
 ok=true;
 done:
 for(int i=0;i<n;i++)loads[order[i]]=sizes[order[i]]=0;
 return ok;
}
#include <map>
#include <set>
struct Node{Key key;Values v;};
vector<Node> allnodes[57][4096];
struct Edge{int c;const Action* e;};vector<Edge> incoming[4096];
struct Path{const Action*e;const Values*v;};vector<Path>path;
int caps8[]={248,268};int terminal,branch; long long visited,split,intersected,parents;
int maxdepth;

Output of(const Values&v){
 Output r{};int pos[9];copy_n(offset,9,pos);
 for(int i=0;i<256;i++)r.v[pos[card(i)]++]=v.u[i];
 for(int k=0;k<=8;k++)sort(r.v+offset[k],r.v+offset[k+1]);
 return r;
}
Values forward(const Values&v,const Path&p){
 auto&e=*p.e;Values w=*p.v;
 for(auto &a:e.plans){
   int q=0;for(int j=0;j<a.num;j++)q+=v.u[a.src[j]];
   auto&b=w.u[a.dst];b=min(int(b),q);
 }
 int const*g=member[e.groups];for(int d=0;d<256;d++)w.u[d]=min(w.u[d],w.u[g[d]]);
 return w;
}
constexpr int bin(int n,int k){return k<0||k>n?0:k==0||k==n?1:bin(n-1,k-1)+bin(n-1,k);}
long long sq(long long z){return z*z;}
const int TT[][3]={{4,24,0},{3,19,2},{2,18,4},{1,21,6}};
// Test 40 * (Phi - 25912) minus 37 or 40 times the squared deficit.
// For an original word the stronger test with coefficient 37 suffices.
// The transformed word respects the smaller cap, so use coefficient 40.
long long score(const Output&q,int n=248){
 long long total=0; int cum5[57]={},cum6[29]={};
 for(int i=0;i<70;i++)total+=sq(sq(q.v[offset[5]-1-i]));
 for(int i=0;i<56;i++)cum5[i+1]=cum5[i]+sq(q.v[offset[6]-1-i]);
 for(int i=0;i<28;i++)cum6[i+1]=cum6[i]+sq(q.v[offset[7]-1-i]);
 int bonus=0;
 for(auto&t:TT)bonus=max(bonus,3*cum6[t[0]]+3*cum5[t[1]]+5*cum5[t[2]]);
 total+=2*(bonus+cum5[56]+cum6[28]);
 for(int i=offset[7];i<offset[8];i++)total+=2*sq(q.v[i]);
 return 20*(total-51824)-(n==248?40:37)*(sq(n)-sq(q.v[255]));
}
long long exactscore(const Values&u, const Output&w, int n=248){
 static int memo[256][5];static long long ar[256][5],stamp=1;
 ++stamp;
 auto solve=[&](auto&& recur,int m,int t)->int{
  if(!t)return 0;
  if(ar[m][t]==stamp)return memo[m][t];
  int x=m&-m,p=(card(m)>2*t)?recur(recur,m^x,t):0;
  for(int h=m^x;h;h&=h-1){
   int pair=(h&-h)|x;
   p=max(p,int(sq(u.u[255^pair]))+recur(recur,m^pair,t-1));
  }
  ar[m][t]=stamp;return memo[m][t]=p;
 };
 long long total=0; int cum5[57]={},cum6[29]={};
 for(int i=0;i<70;i++)total+=sq(sq(w.v[offset[5]-1-i]));
 for(int i=0;i<56;i++)cum5[i+1]=cum5[i]+sq(w.v[offset[6]-1-i]);
 for(int i=0;i<28;i++)cum6[i+1]=cum6[i]+sq(w.v[offset[7]-1-i]);
 int bonus=0;
 for(auto&t:TT)bonus=max(bonus,3*solve(solve,255,t[0])+3*cum5[t[1]]+5*cum5[t[2]]);
 total+=2*(bonus+cum5[56]+cum6[28]);
 for(int i=offset[7];i<offset[8];i++)total+=2*sq(w.v[i]);
 return 20*(total-51824)-(n==248?40:37)*(sq(n)-sq(w.v[255]));
}

// Local transformations over the labels touched by path and cycle events.
// A positive x denotes a retiring label; x=0 denotes a cycle.
// Every row of a transformation is a sum of up to five input coordinates.
struct SRow{
 int dst;
 int len;
 int src[5];
};
struct TRow{
 int dst;
 int len;
 int src[5];
 int take;
};
struct Trail{
 int n;
 vector<SRow> local;
 vector<TRow> major;
 vector<vector<SRow>> real;
 long long tried=0, deep=0, total=0, failures=0;
 Trail(int n, vector<pair<int,int>> acts):n(n){
  int t=(1<<n);
  vector<vector<int>> rows(t);
  for(int i=0;i<t;i++)rows[i]={i};
  for(auto [x,b]:acts){
   vector<vector<int>> next(t);
   for(int m=0;m<t;m++){
    if((m&b)==b)next[m]=rows[m];
    if(!(m&x))for(int e:rows[m&~b])next[m].push_back(e);
   }
   rows.swap(next);
  }
  int next[9];copy_n(offset,9,next);
  for(int i=0;i<t;i++)if(!rows[i].empty()){
   int nrow=rows[i].size();assert(nrow<=5);
   SRow w{i,nrow,{}};copy_n(rows[i].begin(),nrow,w.src);local.push_back(w);
   for(int l=0;l<=8-n;l++){
    int order=card(i)+l;if(order<4)continue;
    TRow q{next[order],nrow,{},bin(8-n,l)};
    next[order]+=q.take;assert(next[order]<=offset[order+1]);
    for(int j=0;j<nrow;j++)q.src[j]=offset[card(w.src[j])+l+1]-1;
    major.push_back(q);
   }
  }
  // For each subset of the touched labels, test every distinct relabeling
  // of the localized operator.  The outside coordinates are unchanged.
  for(int b=0;b<256;b++)if(card(b)==n){
   vector<int> p;for(int i=1;i<256;i*=2)if(b&i)p.push_back(i);
   set<vector<vector<int>>> seen;
   do{
    int maplabel[64]={};assert(t<=64);
    for(int i=1;i<t;i++)maplabel[i]=maplabel[i&(i-1)]|p[__builtin_ctz(unsigned(i))];
    vector<vector<int>> sig;
    for(auto &w:local){
     vector<int> e{maplabel[w.dst]};for(int j=0;j<w.len;j++)e.push_back(maplabel[w.src[j]]);
     sort(e.begin()+1,e.end());sig.push_back(e);
    }
    sort(sig.begin(),sig.end());
    if(!seen.insert(sig).second)continue;
    real.emplace_back();auto& list=real.back();
    for(auto&r:sig)for(int m=(255^b);;m=(m-1)&(255^b)){
     if(card(r[0]|m)>=4){
       SRow w{r[0]|m,int(r.size()-1),{}};
       for(int j=0;j<w.len;j++)w.src[j]=r[j+1]|m;
       list.push_back(w);
     }
     if(!m)break;
    }
   }while(next_permutation(p.begin(),p.end()));
  }
 }
 bool test(const Values&v,const Output&sorted){
  ++tried;
  Output q{};
  for(const TRow&r:major)for(int j=0;j<r.len;j++)
   for(int k=0;k<r.take;k++)q.v[r.dst+k]+=sorted.v[r.src[j]-k];
  for(int k=4;k<8;k++)sort(q.v+offset[k],q.v+offset[k+1]);
  assert(q.v[255]==sorted.v[255]);
  if(score(q)<=0)return true;
  ++deep;
  for(auto &list:real){
   ++total;Values u{};int pos[9];copy_n(offset,9,pos);
   for(auto&r:list){
    int a=0;for(int j=0;j<r.len;j++)a+=v.u[r.src[j]];
    u.u[r.dst]=a;q.v[pos[card(r.dst)]++]=a;
   }
   for(int i=4;i<8;i++){
    fill(q.v+pos[i],q.v+offset[i+1],0);
    sort(q.v+offset[i],q.v+offset[i+1]);
   }
   if(score(q)>0&&exactscore(u,q)>0){++failures;return false;}
  }
  return true;
 }
 void print(){
  printf("kernel %d wires, %zu placements, %lld checked, %lld detailed, %lld placements tested, %lld subdivided\n",n,real.size(),tried,deep,total,failures);
 }
};
// First tail, linked swaps, a shared path, disjoint paths, a relay
Trail one(3,{{1,3},{0,6}});
Trail chaincase(4,{{1,3},{0,6},{0,12}});
Trail sharedcase(5,{{1,11},{0,6},{0,24}});
Trail doublecase(6,{{1,3},{8,24},{0,6},{0,48}});
Trail relaycase(5,{{1,3},{0,6},{2,10},{0,24}});
Trail chain3(5,{{1,3},{0,6},{0,12},{0,24}});
Trail fork3(5,{{1,3},{0,6},{0,12},{0,18}});
long long best_score[2]={-9999999,-9999999};
bool advance(const Values&v){
 auto w=of(v);
 long long p=score(w,caps8[branch]);
 if(!branch)p+=3*(sq(248)-sq(w.v[255]));
 if(p>0)return false;
 best_score[branch]=max(best_score[branch],p);
 if(terminal<=49&&(!chain3.test(v,w)||!fork3.test(v,w)))return false;
 if(terminal<=53&&!one.test(v,w))return false;
 if(terminal<=51&&!chaincase.test(v,w))return false;
 if(terminal<=50&&(!sharedcase.test(v,w)||!doublecase.test(v,w)||!relaycase.test(v,w)))return false;
 return true;
}
// If an envelope cannot be certified against the current scalar test,
// descend one layer through all possible predecessor keys. Reapply the
// accumulated fixed path and intersect its envelope with each stored
// destination envelope. The induction ends at a certified bound or a key
// admitting no predecessor. A depth-limit hit aborts without certification.
void certify(int t,int code,const Node&n){
 visited++;
 Values v=n.v;
 for(auto j=path.rbegin();j!=path.rend();++j)v=forward(v,*j);
 if(advance(v))return;
 if(t==0 || int(path.size())>=24){
   fprintf(stderr,"failure at %d, t%d depth %zu\n",terminal,t,path.size());
   
   exit(2);
 }
 split++;maxdepth=max(maxdepth,int(path.size()+1));
 for(auto&edge:incoming[code]){
   auto&e=*edge.e;
   int t0=t-e.units;
   if(t0<0)continue;
   for(auto&p:allnodes[t0][edge.c]){
      intersected++;
      if(!hits(p.key,e,n.key))continue;
      parents++;
      path.push_back({&e,&n.v});certify(t0,edge.c,p);path.pop_back();
   }
 }
}

int main(){
 set<int>codes;
 for(width=5;width<=8;width++){
  full=(1<<width)-1;
  for(auto &x:cache)vector<Action>().swap(x);
  string rootkey("\1\10\0\1\0",5);
  rootkey[0]=(1+(1<<width))&255;rootkey[1]=width;
  auto&root=level[0][rootkey];
  root.u[full]=1;
  int budget=width*(width-1);
  printf("width cost keys max_J max_Phi accepted attempted\n");
  int global=0;
  for(int t=0;t<=budget;t++){
   int best=0;long long phi=0;trans=0;nvalid=0;
   for(auto &it:level[t]){
     auto&key=it.first;
     auto&v=it.second;
     int code=Byte(key[0])+256*Byte(key[1]);
     close(code);finish(code,key,v);
     best=max(best,int(v.u[full]));
     if(width==8){
       long long q=0;
       for(int i=0;i<256;++i){
         assert(v.u[i]<4096);
         long long w=1LL*v.u[i]*v.u[i^255];q+=w*w;
       }
       phi=max(phi,q);
       codes.insert(code);
       allnodes[t][code].push_back(Node{key,v});
     }
     if(t<=budget-2){
       auto&ops=actions(code);
       for(auto&e:ops)if(t+e.units<=budget){++trans;store(t,key,v,e);}
     }
   }
   if(width==8){
     assert(best<=caps8[t==56]);
     assert(phi<=(t==56?195472:174832));
   }
   global=max(global,best);
   printf("%d %2d %zu %d %lld %d %lld\n",width,t,level[t].size(),best,phi,nvalid,trans);
   fflush(stdout);
   Table().swap(level[t]);
  }
  printf("width %d largest J bound %d\n",width,global);
 }
 for(int c:codes){
   close(c);
   for(const auto&e:actions(c)) incoming[e.groups].push_back({c,&e});
 }

 printf("cost nodes splits candidates predecessors maximum_depth\n");
 for(int t=0;t<=56;t++){
   branch=(t==56);terminal=t;
   for(int c:codes)for(auto&n:allnodes[t][c])certify(t,c,n);
   printf("%d %lld %lld %lld %lld %d\n",t,visited,split,intersected,parents,maxdepth);fflush(stdout);
 }
 printf("worst regular %lld %lld\n",best_score[0],best_score[1]);
 one.print();chaincase.print();sharedcase.print();doublecase.print();relaycase.print();
 chain3.print();fork3.print();puts("all suffix bounds verified");
}
