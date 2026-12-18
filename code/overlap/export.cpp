// Finite proof for the midpoint decomposition at order 16.
// Compile: g++ -std=c++20 -O3 split16.cpp -o split16
// Run: ./split16
// No inputs. Keep assertions enabled. The 8-coordinate envelope calculation
// is preceded by analogous calculations on 5, 6 and 7 coordinates.
// Labels >= width are never used and always occupy one trailing dummy group.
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
long long excess(const Output&r,int c,const Output&s,int d){
 auto z=mixed(r,s);
 long long a=r.v[255], b=s.v[255];
 return 2*(z-51824)-1*(caps8[c]*caps8[c]+caps8[d]*caps8[d]-a*a-b*b);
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
Values forward(const Values&v,const Path&p){
 auto&e=*p.e;Values w=*p.v;
 for(auto &a:e.plans){
   int q=0;for(int j=0;j<a.num;j++)q+=v.u[a.src[j]];
   auto&b=w.u[a.dst];b=min(int(b),q);
 }
 int const*g=member[e.groups];for(int d=0;d<256;d++)w.u[d]=min(w.u[d],w.u[g[d]]);
 return w;
}
// If an envelope cannot be certified against the current Pareto vectors,
// descend one layer through all possible predecessor keys. Reapply the
// accumulated fixed path and intersect its envelope with each stored
// destination envelope. The induction ends at a certified bound or a key
// admitting no predecessor. A depth-limit hit aborts without certification.
void certify(int t,int code,const Node&n){
 visited++;
 Values v=n.v;
 for(auto j=path.rbegin();j!=path.rend();++j)v=forward(v,*j);
 auto r=of(v);
 if(acceptable(r,branch))return;
 if(t==0 || int(path.size())>=24){
   fprintf(stderr,"failure at %d, t%d depth %zu\n",terminal,t,path.size());
   acceptable(r,branch,true);printvec(r);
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
 int sums[9][9][80]={};
 FILE *g=fopen("ranks.txt","w"); assert(g);
 for(width=2;width<=8;width++){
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
     if(width < 8) {
        vector<int> a[9];
        for(int i=0;i<=full;i++) a[card(i)].push_back(v.u[i]);
        for(int k=0;k<=width;k++) {
           sort(a[k].rbegin(),a[k].rend());
           int sum=0;
           for(int i=0;i<int(a[k].size());i++) {
              sum += a[k][i];
              int& m=sums[width][k][i]; m=max(m,sum);
           }
        }
     }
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
  if(width < 8) for(int k=0;k<=width;k++){
     fprintf(g,"%d %d",width,k);
     for(int a: sums[width][k]) if(a) fprintf(g," %d",a);
     fprintf(g,"\n");
  }
  fflush(g);
 }
 for(int c:codes){
   close(c);
   for(const auto&e:actions(c)) incoming[e.groups].push_back({c,&e});
 }
 // Seed sharp witnesses for both classes so later refinements must preserve them.
 for(int c=0;c<=1;c++){
   Values v{};
   for(int i=0;i<256;i++){
     int q=1;
     for(int h:{i&15,i>>4})q*=h==15?10:((h&3)==3||(h&12)==12)?2:1;
     v.u[i]=q;
   }
   v.u[255]=caps8[c];assert(acceptable(of(v),c));
 }
 printf("cost sizeA sizeB nodes splits candidates predecessors maximum_depth\n");
 for(int t=0;t<=56;t++){
   branch=(t==56);terminal=t;
   for(int c:codes)for(auto&n:allnodes[t][c])certify(t,c,n);
   printf("%d %zu %zu %lld %lld %lld %lld %d\n",t,frontier[0].size(),frontier[1].size(),visited,split,intersected,parents,maxdepth);fflush(stdout);
 }
 printf("undominated vectors %zu %zu\n",frontier[0].size(),frontier[1].size());
 int fail=0;
 for(int c=0;c<=1;c++)for(int d=c;d<=1;d++){
   long long worst=-(1LL<<60),mx=0,x=0,y=0;
   for(const auto&r:frontier[c])for(const auto&s:frontier[d]){
     auto z=mixed(r,s);
     long long a=r.v[255], b=s.v[255];
     if(a>caps8[c]||b>caps8[d])fail=1;
     auto lhs=2*(z-51824)-1*(caps8[c]*caps8[c]+caps8[d]*caps8[d]-a*a-b*b);
     if(lhs>worst){worst=lhs;mx=z;x=a;y=b;}
   }
   if(worst>0)fail=1;
   printf("caps %d %d worst %lld Z %lld endpoints %lld %lld\n",caps8[c],caps8[d],worst,mx,x,y);
 }
 printf("%s\n",fail?"weighted bound unresolved":"weighted bound verified");
 assert(!fail);
 for(int c=0;c<2;c++)for(const auto& p:frontier[c]){
    fprintf(g,"8 %d",c);
    for(int k=0;k<=8;k++)for(int i=offset[k+1]-1;i>=offset[k];i--)fprintf(g," %d",int(p.v[i]));
    fprintf(g,"\n");
 }
 assert(!ferror(g)); int status=fclose(g); assert(!status);
 return fail;
}
