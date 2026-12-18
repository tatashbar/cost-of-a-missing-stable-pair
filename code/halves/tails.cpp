#include <iostream>
// Upper bounds on all tails of the antichain size distribution of a
// genuine history on m=5,6,7,8 men. Derived from split16.cpp.
// Compile with g++ -std=c++20 -O3 tails.cpp -o tails (assertions active).
// No inputs. Columns: order, cost, number of states,
// tail count bounds for k=0,1,2,3,4, then attempts and accepted.
// T_j counts antichains of size at least j in the filter domain.
// Closed domain recurrence replaces multiplication by x^r with
// T'_j = T_max(0,j-r). Histories sharing a key are merged by maxima.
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
struct Z{
 uint16_t a[5];
 Z(int n=0):a{static_cast<uint16_t>(n),0,0,0,0}{}
 void up(const Z&r){for(int j=0;j<5;j++)a[j]=max(a[j],r.a[j]);}
 void down(const Z&r){for(int j=0;j<5;j++)a[j]=min(a[j],r.a[j]);}
 void add(const Z&r,int k){
  for(int j=0;j<5;j++){
   int x=a[j]+r.a[max(0,j-k)];
   assert(x<65536);a[j]=x;
  }
 }
};
std::ostream& operator<<(std::ostream&out,const Z&t){
 for(int j=0;j<5;j++)out<<" "<<t.a[j];
 return out;
}
struct Values {Z u[256];};
using Table = unordered_map<Key,Values>;
Table level[57];
struct Plan {Byte dst,num,src[16],mul[16];};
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
   // needed in the filter count recurrence. Each nonempty closed D has such a list.
   for(int x=1;x<(1<<blocks.size());x++){
     int d=0;for(int j=0;j<int(blocks.size());j++)if(x>>j&1)d|=blocks[j];
     if(d>full)continue;
     Plan p{};p.dst=image[d];
     int masks=x&((1<<next.size())-1);
     for(int h=masks;;h=(h-1)&masks){
       int z=d;for(int j=0;j<int(next.size());j++)if(h>>j&1)z^=next[j];
       p.mul[p.num]=card(h);p.src[p.num++]=z;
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
// Tail counts at the same key are merged by componentwise maxima.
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
     Z q;for(int j=0;j<p.num;j++)q.add(v.u[p.src[j]],p.mul[j]);
     auto &a=u.u[p.dst];
     a.up(q);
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
unordered_map<U,Z> limits[9];
Z lookup(int n,auto& tab,U h){auto it=tab[n].find(h); return it==tab[n].end()?0:it->second;}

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
    if(k==0){v.u[i]=1;continue;}
    Z q=v.u[d];
    if(k<width&&k>=5){
       Z q2=lookup(k,limits,z[d]);
       for(int a=0;a<ng;a++)if(d&gs[a])q2.up(v.u[d^gs[a]]);
       q.down(q2);
    }
    if(width<8 && d==full){
       Z &best=limits[width][z[d]]; best.up(q);
    }
    v.u[i]=q;
 }
 
}


#include <iostream>
#include <cmath>
int main(){
 for(width=5;width<=8;width++){
  full=(1<<width)-1;
  for(auto &x:cache)vector<Action>().swap(x);
  string rootkey("\1\10\0\1\0",5);
  rootkey[0]=(1+(1<<width))&255;rootkey[1]=width;
  auto&root=level[0][rootkey];root.u[full]=1;
  int budget=width*(width-1);
  Z global;
  for(int t=0;t<=budget;t++){
   Z best; trans=0; nvalid=0;
   for(auto &it:level[t]){
     auto&key=it.first;auto&v=it.second;
     int code=Byte(key[0])+256*Byte(key[1]);
     close(code);finish(code,key,v);
     best.up(v.u[full]);
     if(t<=budget-2){
       auto&ops=actions(code);
       for(auto&e:ops)if(t+e.units<=budget){trans++;store(t,key,v,e);}
     }
   }
   global.up(best);
   cout<<width<<" "<<t<<" "<<level[t].size()<<" "<<best<<" "<<trans<<" "<<nvalid<<endl;
   Table().swap(level[t]);
  }
  cout<<"order "<<width<<" upper "<<global<<endl;
 }
}
