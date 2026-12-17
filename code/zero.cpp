// One zero-weight switch in the weighted antichain sum at cost 56.
// Compile using g++ -std=c++20 -O3 zero.cpp -o zero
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
static_assert(sizeof(int)==4);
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
 vector<Plan> plans; int units; Byte change[4];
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
     if(card(y)==2)e.change[__builtin_ctz(j)]=y;e.opt[j]=image[y];e.add[j]=card(y)/2;
   }
   // For each closed new union D of groups, generate the list of old domains
   // needed in the filter count recurrence. Only large D require envelopes.
   for(int x=1;x<(1<<blocks.size());x++){
     int d=0;for(int j=0;j<int(blocks.size());j++)if(x>>j&1)d|=blocks[j];
     if(d>full)continue;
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
struct Compressed{
  uint32_t* ptr;
};
vector<Compressed> level[57];
deque<vector<uint32_t>> smallv[57];
int at[4096][256],pop[4096]; int revm[4096][256];
void findord(int code){
 if(pop[code])return;
 for(int d=0;d<=full;d++)if(member[code][d]==d){
    revm[code][pop[code]]=d;at[code][d]=pop[code]++;
 }
}
void pack(int t,int i,Values &v){
 int code=codeof(i);
 findord(code);
 auto&r=smallv[t].emplace_back(pop[code]);
 level[t][i].ptr=r.data();
 for(int j=0;j<pop[code];j++)r[j]=v.u[revm[code][j]];
}
Values unpack(int t,int i){
 Values v{};auto ptr=level[t][i].ptr;int code=codeof(i);
 for(int j=0;j<=full;j++)v.u[j]=ptr[at[code][member[code][j]]];
 return v;
}
vector<Values*> raw[57];
deque<Values> mem[57];
vector<int> reached[57];
int goal=190112,depth;
long long checks,subs;

// c: linear form in *old* E with integral coefficients scaled by 256.
// Initially one term at 255. Every subtraction of two slots divides
// the coefficient by four. Project old domains to unions of groups.
struct Pay { int cost=0; int u[256]={}; };
unordered_map<string,int> memo;
vector<pair<int,int>> path;
long long skips=0;
bool proof(int t,int i,const Pay&c,bool marked){
 checks++;
 auto ptr=level[t][i].ptr;int code=codeof(i);
 long long bound=c.cost;
 for(int j=0;j<pop[code];j++)bound+=1ll*ptr[j]*c.u[revm[code][j]];
 if(bound<=goal*256ll)return true;
 if(t==0){
    if(!marked)return true;
    fprintf(stderr,"FAIL bound=%lld t=%d id=%d",bound/256,t,i);
    for(auto [n,r]:path)fprintf(stderr," %d/%d",n,r);
    fprintf(stderr,"\n");return false;
 }
 string k;
 k.append((const char*)&i,4);k.push_back(t);k.push_back(marked);
 for(int j=0;j<pop[code];j++){
   int m=revm[code][j]; if(!c.u[m])continue;
   k.push_back(m);k.append((const char*)&c.u[m],4);
 }
 auto [itr,ok]=memo.try_emplace(k,c.cost);
 if(!ok && itr->second>=c.cost){skips++;return true;}
 itr->second=c.cost;
 depth=max(depth,int(path.size()+1));
 if(++subs%20000==1)fprintf(stderr,"t=%d i=%d subs=%lld checks=%lld skips=%lld memo=%zu depth=%d\n",t,i,subs,checks,skips,memo.size(),depth);
 bool any=false;
 for(auto&p:pre[i]){
   auto&e=*p.e;int b=t-e.units;
   if(p.id>=(int)level[b].size() || !level[b][p.id].ptr)continue;
   any=true;
   int old=codeof(p.id);
   auto g=member[old];auto tab=level[b][p.id].ptr;
   for(int s=marked?-1:e.units-1;s>=-1;s--){
     Pay r; r.cost=c.cost;
     for(auto&pl:e.plans)if(int a=c.u[pl.dst]){
        for(int j=0;j<pl.num;j++){
           int m=pl.src[j];int h=(card(pl.dst)-card(m))/2;
           assert(!(a&((1<<(2*h))-1)));
           int z=(a>>(2*h))*coeff[h];
           if(s>=0 && (pl.dst>>(2*s)&1) && !(m&e.change[s])){
               assert(z%3==0);z=0;
           }
           int d=g[m];
           if(card(d)<4)r.cost+=z*tab[at[old][d]];
           else r.u[d]+=z;
        }
     }
     path.push_back({e.units,s});
     if(!proof(b,p.id,r,marked||s>=0))return false;
     path.pop_back();
   }
 }
 assert(any);return true;
}
Values& box(int t,int i){
 if(i>=(int)raw[t].size())raw[t].resize(max(i+1,(int)keys.size()));
 auto&v=raw[t][i];
 if(!v){v=&mem[t].emplace_back();reached[t].push_back(i);}
 return *v;
}
int main(){
 three_slot_test();
 puts("width switches records raw_bound exceeding_square_bounds transitions");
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
   level[t].resize(raw[t].size()); for(int i:reached[t]){
     auto&key=keys[i];auto&v=*raw[t][i];
     int code=codeof(i);
     close(code);finish(code,key,v); if(width==8)pack(t,i,v);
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
       for(auto&p:e.plans)if(card(p.dst)>=4)u.u[p.dst]=max(int(u.u[p.dst]),value(v,p));
     }
   }
   printf("%d %2d %zu %d %d %lld\n",width,t,reached[t].size(),best,bad,trans);
   fflush(stdout);
   if(width==8&&t<54)assert(best<=187432);
   if(width==8&&t>=54){
     
     Pay c;c.u[255]=256;for(int i:reached[t])if(!proof(t,i,c,t<56))return 3;
     printf("passed %d at %d checks %lld subdivisions %lld depth %d\n",t,goal,checks,subs,depth);fflush(stdout);
   }
   if(width<8)level[t].clear();reached[t].clear();raw[t].clear();mem[t].clear();
  }
 }
 puts("one zero-weight comparison verified");
}
