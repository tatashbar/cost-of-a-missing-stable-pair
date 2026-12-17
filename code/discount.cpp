#include <cstring>
// Refined eight-wire bounds at cost 56. Uses the theorem checked by gram.cpp below the cutoff.
// Compile with assertions enabled: g++ -std=c++20 -O3 discount.cpp -o discount, or with Microsoft C++: build.bat discount
// Run ./discount in a 64-bit environment. No external inputs are used.
// Widths five through seven also furnish bounds for proper subdomains.
// Labels at least the active width belong to a final dummy group.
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


#include <string>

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

// The Gram test uses entries in wire order for every flattening.

using L=long long;
#ifdef _MSC_VER
#include "u128.h"
using big=U128;
#else
using big=__int128;
#endif
long long fail[9][9],heavy[9],extra[9];

int unit[9]={1,4,21,96,442,2027,9296,42628,195472};
struct Fl {int k;vector<int>r,c;};
vector<Fl> plans;
void buildplans(){
 plans.clear();
 for(int b=1;b<=full;b++){
    int k=card(b);
    if(k>4||(width==8&&k==width))continue;
    Fl f;f.k=k;
    for(int j=b;;j=(j-1)&b){f.r.push_back(j);if(!j)break;}
    for(int j=full^b;;j=(j-1)&(full^b)){f.c.push_back(j);if(!j)break;}
    plans.push_back(f);
 }
}
int w4(int r){return card(r)==1?4:card(r)==3?1:2;}
// ar(T) = 2 * 4^|T| * g(T), i.e., twice 2^width times
// the tilted tensor. w4 is twice the positive row weight.
// A weighted Frobenius certificate implies the corresponding fourth
// Schatten norm bound. Otherwise compute the weighted Gram sum directly.
#include <map>
struct Output {
  uint16_t v[256];
  bool operator<(const Output&b)const{return memcmp(v,b.v,sizeof v)<0;}
  bool operator==(const Output&b)const{return memcmp(v,b.v,sizeof v)==0;}
};
// At each cardinality sort E(D) in increasing order, so scalar products
// across complementary cardinalities upper-bound every actual matching
// of components. Dominance here affects only output, never transitions.
int offset[]={0,1,9,37,93,163,219,247,255,256};
vector<Output> frontier[2];
bool dominates(const Output&a,const Output&b){
 for(int j:{255,254,252,246,236,162,218})
   if(a.v[j]<b.v[j])return false;
 for(int j=254;j>=0;j--)if(a.v[j]<b.v[j])return false;
 return true;
}

long long mixed(const Output&r,const Output&s){
 long long z=0;
 for(int k=1;k<=7;k++){
   int j=offset[8-k];
   for(int i=offset[k];i<offset[k+1];i++){
     long long u=1LL*r.v[i]*s.v[j++];
     z+=u*u;
   }
 }
 return z;
}


int discount(int a){
 a=min(248,a);
 return min(268*268-a*a,603*(248-a));
}
Output of(const Values&v){
 Output r{};int pos[9];copy_n(offset,9,pos);
 for(int i=0;i<256;i++)r.v[pos[card(i)]++]=v.u[i];
 for(int k=0;k<=8;k++)sort(r.v+offset[k],r.v+offset[k+1]);
 return r;
}
long long excess(const Output&r,int c,const Output&s,int d){
 auto z=mixed(r,s);
 long long a=r.v[255], b=s.v[255];
 return 2*(z-51824)-1*(discount(a)+discount(b));
}
void printvec(const Output&r){
 for(int k=1;k<=8;k++){
  map<int,int>hist;for(int j=offset[k];j<offset[k+1];j++)hist[r.v[j]]++;
  for(auto[x,n]:hist)fprintf(stderr,"%dx%d ",x,n);fprintf(stderr,"|");
 }
 fprintf(stderr,"\n");
}
bool acceptable(const Output&r,int c,bool debug=false){
 auto&list=frontier[c];
 for(auto it=list.rbegin();it!=list.rend();++it)if(dominates(*it,r))return true;
 if(excess(r,c,r,c)>0)return false;
 for(int d=0;d<2;d++)for(const auto&s:frontier[d]){
   if(excess(r,c,s,d)>0){
     if(debug){fprintf(stderr,"conflict %d %d deficit %lld\n",c,d,excess(r,c,s,d));printvec(r);printvec(s);}
     return false;
   }
 }
 for(int j=int(list.size())-1;j>=0;j--)if(dominates(r,list[j])){swap(list.back(),list[j]);list.pop_back();}
 list.push_back(r);
 return true;
}
int tensor(const Values&v,int t){
 if(width==8){
    Values x=v;x.u[255]=min(int(x.u[255]),248);
    if(!acceptable(of(x),0))return 1;
    if(v.u[255]<=186)return 0; // old Gram inequality
 }
 int ar[256];L sum=0,plus=0;
 L u=4LL*(1LL<<(2*width))*unit[width];
 for(int j=0;j<=full;j++){
   int a=v.u[full^j];
   assert(a<4096);int q=2*a*a;
   if(!j&&width==8){q=2*268*268-discount(a);}
   assert(q<200000);L f=L(q)<<(2*card(j));assert(f<(1<<20));ar[j]=f;
   sum+=f*f;
   if(card(j)>=1&&card(j)<=width-3)plus+=f*f;
 }
 if(sum+plus<=u)return 0;
 extra[width]++;
 bool flag=false;
 if(sum>u){
    heavy[width]++;
    if(width<8){fail[width][0]++;flag=true;}
 }
 for(auto&pl:plans){
    int k=pl.k;
    if(k!=4&&sum<=u)continue;
    if(k==4){
      L x=0;
      for(int r:pl.r)for(int c:pl.c)x+=L(w4(r))*ar[r|c]*ar[r|c];
      if(x<=2*u)continue;
    }
    big z=0;
    for(int i:pl.r)for(int j:pl.r)if(i<=j){
      L a=0;
      for(int c:pl.c)a+=L(ar[i|c])*ar[j|c];
      z+=big(a)*a*(i==j?1:2)*(k==4?w4(i)*w4(j):4);
    }
    big goal=big(4)*u*u;
    if(z>goal)return 1;
 }
 return flag;
}
// Recompute small-mask transition when a terminal bound needs refinement.

#include <set>
struct Node{Key key;Values v; int id;};
struct Arc{int id;const Action*e;};
vector<vector<Arc>> arcs;
unordered_map<Key,int> ids;
vector<vector<const Node*>> keytimes;
void backlink(int id,const Key&key,const Action&e){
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

   auto h=ids.find(dst);
   if(h!=ids.end())arcs[h->second].push_back({id,&e});
 }
 done:
 for(int i=0;i<n;i++)loads[order[i]]=sizes[order[i]]=0;
}

vector<Node> allnodes[57][4096];

struct Path{const Action*e;const Values*v;};vector<Path>path;
int caps8[]={248,268};int terminal; long long visited,split;
int maxdepth;

Values forward(const Values&v,const Path&p){
 auto&e=*p.e;Values w=*p.v;
 for(auto &a:e.plans){
   int q=0;for(int j=0;j<a.num;j++)q+=v.u[a.src[j]];
   auto&b=w.u[a.dst];b=min(int(b),q);
 }
 
 return w;
}
// If an envelope cannot be certified against the current Pareto vectors,
// descend one layer through all possible predecessor keys. Reapply the
// accumulated fixed path and intersect its envelope with each stored
// destination envelope. The induction ends at a certified bound or a key
// admitting no predecessor. A depth-limit hit aborts without certification.
vector<Values> passed,failed;
int current_code; vector<int> important;
bool test_at_terminal(const Values&v) {
  for(auto i=passed.rbegin();i!=passed.rend();++i){
    if(v.u[255]>i->u[255])continue;
    bool dom=true;
    for(auto d:important)if(v.u[d]>i->u[d]){dom=false;break;}
    if(dom)return true;
  }
  for(auto i=failed.rbegin();i!=failed.rend();++i){
    if(v.u[255]<i->u[255])continue;
    bool dom=true;
    for(auto d:important)if(v.u[d]<i->u[d]){dom=false;break;}
    if(dom)return false;
  }
  Values x=v;const auto g=member[current_code];for(int d=0;d<256;d++)x.u[d]=v.u[g[d]];
 if(tensor(x,terminal)){
  for(int j=int(failed.size())-1;j>=0;--j){
    bool dom=true;
    for(auto d:important)if(v.u[d]>failed[j].u[d]){dom=false;break;}
    if(dom){swap(failed[j],failed.back());failed.pop_back();}
  }
  failed.push_back(v);
  return false;
 }
  for(int j=int(passed.size())-1;j>=0;--j){
    bool dom=true;
    for(auto d:important)if(v.u[d]<passed[j].u[d]){dom=false;break;}
    if(dom){swap(passed[j],passed.back());passed.pop_back();}
  }
  passed.push_back(v);
  return true;
}

// Each box covers a contiguous interval of predecessor arcs. At a
// non-root box, v is their coordinatewise maximum after the last action.
// The root simply uses the original dynamic-programming bound.
struct Box {
 Values v;
 unsigned l,r;
 Box *a=nullptr,*b=nullptr;
};
struct Tree {
 struct Child{const Node*p; const Action*e;};
 vector<Child> ch;
 vector<int> masks;
 Box root;
 // Both lists concern the present node BEFORE applying any fixed suffix.
 // prior covers this node by a previous subdivision, independent of what
 // suffix originally requested that subdivision. work builds a new cover.
 vector<Values> prior,work;
 void accept(const Values&v){
    for(auto &x:work){
      if(x.u[255]<v.u[255])continue;
      bool ok=true;for(int d:masks)if(x.u[d]<v.u[d]){ok=false;break;}
      if(ok)return;
    }
    for(int j=work.size()-1;j>=0;j--){
      auto &x=work[j];
      if(x.u[255]>v.u[255])continue;
      bool ok=true;for(int d:masks)if(x.u[d]>v.u[d]){ok=false;break;}
      if(ok){swap(work[j],work.back());work.pop_back();}
    }
    work.push_back(v);
 }
};
long long seeds, boxes, leaves, roots;
unordered_map<const Node*,Tree> forest;
void splitbox(Tree&tr,Box&box,const Node&n){
 int r=box.r,l=box.l;
 auto&ch=tr.ch;auto&ma=tr.masks;
 int M=ma.size(),N=r-l;
 vector<uint16_t> u(M*N);
 int lo[128],hi[128];fill(lo,lo+M,10000);fill(hi,hi+M,0);
 for(int i=l;i<r;++i){
   auto&p=ch[i]; auto&v=p.p->v;
   int j=0; assert(p.e->plans.size()==ma.size());
   for(auto&pl:p.e->plans){
      int q=0;for(int k=0;k<pl.num;++k)q+=v.u[pl.src[k]];
      q=min(q,int(n.v.u[pl.dst]));
      assert(ma[j]==pl.dst);
      u[(i-l)*M+j]=q;
      lo[j]=min(lo[j],q);hi[j]=max(hi[j],q);
      j++;
   }
 }
 int best=0,at=0;
 for(int j=0;j<M;j++){
   int sc=(hi[j]-lo[j])<<(8-card(ma[j]));
   if(sc>best){best=sc;at=j;}
 }
 if(best==0){return;}
 int m=(hi[at]+lo[at])/2;
 box.a=new Box{n.v};box.b=new Box{n.v};
 boxes+=2;
 for(int d:ma)box.a->v.u[d]=box.b->v.u[d]=0;
 int h=l;
 for(int i=l;i<r;i++){
   auto *p=&u[(i-l)*M];
   bool ok=p[at]<=m;
   auto&v=ok?box.a->v:box.b->v;
   for(int j=0;j<M;j++)v.u[ma[j]]=max(v.u[ma[j]],p[j]);
   if(ok){swap(ch[h],ch[i]);h++;}
 }
 assert(l<h&&h<r);
 box.a->l=l;box.a->r=h;box.b->l=h;box.b->r=r;
}
// A null result certifies the original upper vector under the current
// suffix. Otherwise the returned prior list covers the parent histories,
// and each list element is certified under that suffix.
Tree* certify(int t,int code,const Node&n);
void refine(int t,const Node&n,Tree&tr,Box&b){
 if(!b.a && b.r-b.l>12)splitbox(tr,b,n);
 if(b.a){
    for(auto* child:{b.a,b.b}){
       visited++;Values v=child->v;
       for(auto j=path.rbegin();j!=path.rend();++j)v=forward(v,*j);
       if(!test_at_terminal(v))refine(t,n,tr,*child);else tr.accept(child->v);
    }
 }else for(unsigned i=b.l;i<b.r;i++){
   leaves++;auto&p=tr.ch[i];
   path.push_back({p.e,&n.v});auto res=certify(t-p.e->units,0,*p.p);
   if(!res)tr.accept(forward(p.p->v,path.back()));
   else for(auto&vv:res->prior)tr.accept(forward(vv,path.back()));
   path.pop_back();
 }
}
Tree* certify(int t,int code,const Node&n){
 visited++;
 Values v=n.v;
 for(auto j=path.rbegin();j!=path.rend();++j)v=forward(v,*j);
 if(path.empty()){
   if(!tensor(v,terminal))return nullptr;
   passed.clear();failed.clear();important.clear();roots++;current_code=code;
   for(int i=255;i>0;i--)if(card(i)>=5 && member[code][i]==i)important.push_back(i);
 }else if(test_at_terminal(v))return nullptr;
 if(split%100000==1000)fprintf(stderr,"t=%d roots=%lld visited=%lld splits=%lld maxdepth=%d trees=%zu seeds=%lld boxes=%lld leaves=%lld\n",terminal,roots,visited,split,maxdepth,forest.size(),seeds,boxes,leaves);
 if(t==0 || int(path.size())>=28){fprintf(stderr,"failure at %d, t%d depth %zu\n",terminal,t,path.size());fprintf(stderr,"J=%d\n",v.u[255]);acceptable(of(v),0,true);exit(2);}
 split++;maxdepth=max(maxdepth,int(path.size()+1));
 auto [it,created]=forest.try_emplace(&n);
 auto&tr=it->second;
 if(created){
  for(auto&edge:arcs[n.id]){
   auto&e=*edge.e;
   int t0=t-e.units;
   if(t0<0)continue;
   auto p=keytimes[edge.id][t0];
   if(!p)continue;
   tr.ch.push_back({p,&e});seeds++;
  }
  assert(!tr.ch.empty()); tr.ch.shrink_to_fit(); tr.root.l=0;tr.root.r=tr.ch.size();
  for(auto&pl:tr.ch.front().e->plans) tr.masks.push_back(pl.dst);
  assert(tr.masks.size()<=93);
 }
 if(!tr.prior.empty()){
   bool ok=true;
   for(auto&w:tr.prior){
     Values q=w;for(auto j=path.rbegin();j!=path.rend();++j)q=forward(q,*j);
     if(!test_at_terminal(q)){ok=false;break;}
   }
   if(ok)return &tr;
 }
 tr.work.clear();
 refine(t,n,tr,tr.root);
 swap(tr.prior,tr.work);
 return &tr;
}
int main(){
 // Exact scalar inequalities at the first doubling.
 for(long long j=0;j<=248;j++) for(long long k=0;k<=268;k++){
    if(k>248 && k<268)continue;
    long long d=discount(j),f=discount(k);
    long long z=4*(268*248-j*k)-d-f;
    assert(z>=0 && z<=4*190112);
    assert(z*(8*190112-z)>=16*268*268*(d+f)-8*d*f);
 }

 for(int j=0;j<=268;j++) {
    int d=discount(j);
    assert(d>=0 && (!j || discount(j-1)>=d));
    if(j<=186)assert(d==268*268-j*j);
    if(j>=248)assert(d==0);
 }
 set<int>codes;

 for(width=5;width<=8;width++){
  full=(1<<width)-1;buildplans();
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
     if(width<8)assert(!tensor(v,t));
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

 width=8;full=255;buildplans();
 // Seed sharp witnesses for the proper tree so later refinements must preserve them.
 for(int c=0;c<=0;c++){
   Values v{};
   for(int i=0;i<256;i++){
     int q=1;
     for(int h:{i&15,i>>4})q*=h==15?10:((h&3)==3||(h&12)==12)?2:1;
     v.u[i]=q;
   }
   v.u[255]=248;assert(acceptable(of(v),c));
 }

 int last=56;
 for(int c:codes){
   close(c);
   actions(c);
   for(auto&e:cache[c])for(auto&p:e.plans)for(int i=0;i<p.num;i++)p.src[i]=member[c][p.src[i]];
 }

 for(int t=0;t<=last;t++)for(int c:codes)for(auto&n:allnodes[t][c]){
    auto [it,inserted]=ids.try_emplace(n.key,ids.size());
    if(inserted)keytimes.emplace_back(57,nullptr);
    n.id=it->second;keytimes[n.id][t]=&n;
 }
 arcs.resize(ids.size());
 for(const auto&[k,i]:ids){
    int code=Byte(k[0])+Byte(k[1])*256;
    for(const auto&e:cache[code]){backlink(i,k,e);}
 }
 fprintf(stderr,"reverse index ready %zu keys\n",arcs.size());
 printf("cost visits subdivisions roots trees maximum_depth\n");
 for(int t=56;t<=last;t++){
   terminal=t;
   for(int c:codes)for(auto&n:allnodes[t][c])certify(t,c,n);
   printf("%d %lld %lld %lld %lld %d\n",t,visited,split,roots,(long long)forest.size(),maxdepth);fflush(stdout);
 }
 long long worst=-100000000;
 for(auto&a:frontier[0])for(auto&b:frontier[0])worst=max(worst,excess(a,0,b,0));
 printf("vectors %zu worst %lld\n",frontier[0].size(),worst);
 assert(worst<=0);
 puts("discounted inequalities verified");
}
