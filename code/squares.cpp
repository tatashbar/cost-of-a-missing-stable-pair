// Finite proof for the swap histories with full maximal antichains.
// Compile using g++ -std=c++20 -O3 squares.cpp -o squares
// No input files. Do not disable assertions. Width counts two-man slots.
// Labels outside the current width are in a final dummy group.
#ifdef NDEBUG
#error This program requires assertions.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <deque>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
int card(int m) {return __builtin_popcount(m);}
using Byte = uint8_t;

int width=8,full=255; using Key=string;
struct Values {uint32_t u[256];};

// At each step a pair of slots is replaced by its two cross swaps.
// First check the small exception to the general h*(h-1) bound.
// Each seat remembers the woman currently there and all previous women,
// including the partner from before the initial pair swap. Slot labels
// can be assigned arbitrarily to outputs since we enumerate all pairs.
struct Seat { int partner, seen; };
using Three = array<array<Seat,2>,3>;
int counts[5];
void small(Three a,int h){
 assert(h<=4);
 counts[h]++;
 for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)for(int k:{0,1}){
   Three b=a;
   bool good=true;
   for(int r:{0,1}){
      auto x=a[i][r],y=a[j][r^k];
      if((x.seen&(1<<y.partner))||(y.seen&(1<<x.partner)))good=false;
      b[r?j:i][0]={y.partner,x.seen|(1<<y.partner)};
      b[r?j:i][1]={x.partner,y.seen|(1<<x.partner)};
   }
   if(good)small(b,h+1);
 }
}
void three_slot_test(){
 Three a;
 for(int i=0;i<3;i++)for(int j:{0,1})a[i][j]={2*i+j,3<<(2*i)};
 small(a,0);
 const int expected[5]={1,6,30,48,72};
 assert(equal(counts,counts+5,expected));
 puts("three-slot counts 1 6 30 48 72");
}

// The low byte of a header marks the starts of the latest-switch groups.
// The next byte gives the number of slots participating in the last layer.
// A plan evaluates one coordinate by weighted sums over the old coordinates.
struct Plan {Byte dst,num,src[16];};
struct Action {
 vector<Plan> plans; int units;
 unsigned groups;
 Byte forced[256],allowed[256],added[256],maxBefore[256], opt[16], add[16];
};
vector<Action> cache[4096];
int cap(int m){int p=card(m);return p==3?4:p*(p-1);}
int labels[8];
int fp;
void make_actions(int code,int used,vector<int>&next,int smallest) {
 if(!next.empty()){
   auto &v=cache[code];v.emplace_back();auto &e=v.back();
   e.units=card(used)/2;
   vector<int> blocks=next;
   // Untouched slots keep their original bucket, in original order.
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
   assert(at==8);e.groups=g+(e.units<<9);
   int image[256]={};
   for(int m=1;m<256;m++)image[m]=image[m&(m-1)]|perm[__builtin_ctz(m)];
   for(int j=0;j<(1<<next.size());j++){
     int y=0;for(int k=0;k<(int)next.size();k++)if(j>>k&1)y|=next[k];
     e.opt[j]=image[y];e.add[j]=card(y)/2;
   }
   // For each closed new union D of groups, generate the list of old domains
   // needed in the filter count recurrence. Only large D require envelopes.
   for(int x=1;x<(1<<blocks.size());x++){
     int d=0;for(int j=0;j<int(blocks.size());j++)if(x>>j&1)d|=blocks[j];
     if(card(d)<4 || d>full)continue;
     Plan p{};p.dst=image[d];
     int masks=x&((1<<next.size())-1);
     for(int h=masks;;h=(h-1)&masks){
       int z=d;for(int j=0;j<int(next.size());j++)if(h>>j&1)z^=next[j];
       p.src[p.num++]=z;
       if(!h)break;
     }
     e.plans.push_back(p);
   }
   // For each old filter support, all touched switches are forced into the filter.
   for(int m=0;m<256;m++){
     int req=0,free=0,inside=0;
     for(int k=0;k<(int)next.size();k++){
        if(m&next[k])req|=next[k];else free|=1<<k;
        if(!(next[k]&~m))inside+=card(next[k]);
     }
     e.forced[m]=image[req|m];e.allowed[m]=free;e.added[m]=card(req)/2;
     // Maximum previous switches if all contained switches occur first.
     int t=cap(m)-inside/2;
     
     e.maxBefore[m]=card(m)>4?255:t;
   }
 }
 for(int m=1;m<=full;m++){
    if((used&m)||!(fp&m)||card(m)!=2)continue;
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
int member[4096][256];
// Keys are two header bytes followed by (positive mask,a,c) triples
// in increasing mask order. At size four save a presence indicator in a.
// All high components E(D) attaining the same key are merged by maxima.
struct Arc {int id;const Action *e;};
deque<Key> keys;
deque<vector<Arc>> pre,post;
unordered_map<Key,int> ids;
int findkey(const Key&k){
 auto [j,add]=ids.try_emplace(k,ids.size());
 if(add){ keys.push_back(k); pre.emplace_back();post.emplace_back(); }
 return j->second;
}
// Precompute the arcs once. They depend on the two keys alone. Their
// layer lengths tell us which costs can be joined in the time expansion.
void store(int id, const Key&key,const Action&e){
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
       if(k>cap(z))goto done;
       if(!sizes[z])order[n++]=z;
       if(p==4)sizes[z]=1;else sizes[z]+=a;
       loads[z]=max(loads[z],k);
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
   int j=findkey(dst);
   pre[j].push_back({id,&e});
   post[id].push_back({j,&e});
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

// E(D) is 256 times the weighted sum of filters supported in D. A proper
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
    if(k<4){assert(f[d]<=65535);v.u[i]=256+(f[d]-1)*192;continue;}
    int q=v.u[d];
    if(k<width){
       int q2=lookup(k,limits,z[d]);
       for(int a=0;a<ng;a++)if(d&gs[a])q2=max(q2,int(v.u[d^gs[a]]));
       q=min(q,q2);
    }
    if(width<8 && d==full){
       int &best=limits[width][z[d]]; best=max(best,q);
    }
    assert(0<=q && q<1000000);v.u[i]=q;
 }
 
}



int codeof(int id){auto&key=keys[id];return Byte(key[0])+256*Byte(key[1]);}
// A plan source missing h whole switches has coefficient (3/4)^h.
// All integer divisions are exact since at most four disjoint switches
// can be minimal and the source has at most 8-2h slots.
int coeff[]={1,3,9,27,81};
int value(const Values&v,const Plan&p) {
 int q=0;
 for(int j=0;j<p.num;j++){
   int h=(card(p.dst)-card(p.src[j]))/2;
   assert(!(v.u[p.src[j]] & ((1u<<(2*h))-1)));
   q+=coeff[h]*(v.u[p.src[j]]>>(2*h));
 }
 return q;
}
vector<Values*> level[57];
deque<Values> mem[57];
vector<int> reached[57];
int cutoff=21,goal=187432,depth;
long long checks,subs;
struct Path {const Action*e;const Values*w;};
vector<Path> path;
// Reapply a known suffix one layer at a time. Intersect its output
// with the earlier upper bound for the very same destination key.
Values forward(const Values&v,const Path&p){
 auto &e=*p.e;Values w=*p.w;
 for(auto&pl:e.plans)w.u[pl.dst]=min((int)w.u[pl.dst],value(v,pl));
 auto g=member[e.groups];for(int d=0;d<256;d++)w.u[d]=w.u[g[d]];
 return w;
}
// A failed comparison requires coverage by all possible predecessors.
// No unresolved branch can pass: running beyond the retained levels,
// or finding no incoming arc, aborts the certificate.
bool proof(int t,int i){
 checks++;auto v=*level[t][i];
 for(auto p=path.rbegin();p!=path.rend();++p)v=forward(v,*p);
 if(v.u[255]<=goal)return true;
 if(t<cutoff+4){
   fprintf(stderr,"too deep: t %d v=%u id=%d\n",t,v.u[255],i);return false;
 }
 depth=max(depth,int(path.size()+1));
 if(++subs%2000==1)fprintf(stderr,"t=%d i=%d subs=%lld checks=%lld depth=%d\n",t,i,subs,checks,depth);
 bool any=false;
 for(auto&p:pre[i]){
   int b=t-p.e->units;
   if(p.id>=(int)level[b].size() || !level[b][p.id])continue;
   any=true;
   path.push_back({p.e,level[t][i]});
   if(!proof(b,p.id))return false;
   path.pop_back();
 }
 assert(any);return true;
}
Values& box(int t,int i){
 if(i>=(int)level[t].size())level[t].resize(max(i+1,(int)keys.size()));
 auto&v=level[t][i];
 if(!v){v=&mem[t].emplace_back();reached[t].push_back(i);}
 return *v;
}
int main(){
 three_slot_test();
 puts("width switches records raw_bound exceeding_bound transitions");
 for(width=4;width<=8;width++){
  full=(1<<width)-1;
  ids.clear();keys.clear();pre.clear();post.clear();
  for(auto &x:cache)vector<Action>().swap(x);
  string rootkey("\1\10\0\1\0",5);
  rootkey[0]=(1+(1<<width))&255;rootkey[1]=width;
  box(0,findkey(rootkey)).u[full]=256;
  int budget=width*(width-1);vector<bool>seen;
  for(int t=0;t<=budget;t++){
   int best=0,bad=0;trans=0;
   for(int i:reached[t]){
     auto&key=keys[i];auto&v=*level[t][i];
     int code=codeof(i);
     close(code);finish(code,key,v);
     best=max(best,int(v.u[full]));
     assert(best<1000000);
     if(width==8&&v.u[full]>(t==56?195472:187432))bad++;
     if(t>=budget)continue;
     if(i>=int(seen.size()))seen.resize(i+1,false);
     if(!seen[i]){seen[i]=true;
       for(auto&e:actions(code))store(i,key,e);
     }
     for(auto&edge:post[i]){
       const auto&e=*edge.e;int nx=t+e.units;
       if(nx>budget)continue;
       ++trans;auto&u=box(nx,edge.id);
       for(auto&p:e.plans)u.u[p.dst]=max(int(u.u[p.dst]),value(v,p));
     }
   }
   printf("%d %2d %zu %d %d %lld\n",width,t,reached[t].size(),best,bad,trans);
   fflush(stdout);
   if(width==8&&t<54)assert(best<=187432);
   if(width==8&&t>=54){
     goal=t==56?195472:187432;
     for(int i:reached[t])if(!proof(t,i))return 3;
     printf("passed %d at %d checks %lld subdivisions %lld depth %d\n",t,goal,checks,subs,depth);fflush(stdout);
   }
   if(width<8||t<cutoff){reached[t].clear();level[t].clear();mem[t].clear();}
  }
 }
 puts("all square-transition bounds verified");
}
