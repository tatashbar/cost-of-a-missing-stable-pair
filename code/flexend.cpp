// Ordered omissions with transfers and strict paths, order 16.
// g++ -std=c++20 -O3 -funsigned-char flexend.cpp -o flexend
// Run ./flexend without arguments. All checks require assertions.
// Output at widths 5..8: slots, switches, reached keys, keys stored,
// arcs stored, arcs used, forward bound, keys requiring refinement,
// then maxima for k = 0..14 and k >= 15 before the budget test.
constexpr int MAXC=3;  // retain the latest exceptional support through this size
constexpr int KK=16;   // 0..14 and >=15 omissions
#ifdef NDEBUG
#error Requires assertions
#endif
#include <cstdio>
#include <vector>
#include <string>
#include <cstdint>
#include <cassert>
#include <array>
#include <unordered_map>
#include <algorithm>
#include <deque>

using namespace std;
using U=uint64_t;using B=uint8_t;using Key=string;using V=array<int,256>; using Map=array<B,256>;using P=array<int,8>;
int pc(int i){return __builtin_popcount(i);}
int ix(int i){return __builtin_ctz(i);}
constexpr int KEEP=4;
// Local gate codes: 0 ordinary, 1 loss, 2 repair, 3 transfer.
int n,full;
U mix(U x){x^=x>>25;x*=0x9fb21c651e98df25ULL;x^=x>>37;x*=0xb9e3779b97f4a7c1ULL;return x^(x>>28);}
U hashw(int m,int t,int sleep){return mix(512*pc(m)+t);}
unordered_map<U,int> limits[9];
int cap(int p){return 2*p*(p-1);}
int mul(int t,int v){return t==1?2*v:t==2?v/2:v;}
int term(int t,int v){return (3-(t&1))*v/4;}
struct Seat{int w,m;};
bool good(Seat &x,Seat&y){
 if((x.m>>y.w&1)||(y.m>>x.w&1))return false;
 swap(x.w,y.w);x.m|=1<<x.w;y.m|=1<<y.w;return true;
}
using Board=array<Seat,8>;
struct Small{int row[16],v[16];};
long long calls;
// Exhaust the direct partner states through four slots.  A nonzero
// sleep names the idle slot.  cone tracks descendants of the last
// exceptional gate, excluding the idle label until it is used again.
// At entry there is no exceptional gate and cone is zero.
// Small.row stores counts of principal supports and Small.v stores E.
// Check the last role of every five-gate word ending in a repeated pair at width three.
struct Info { int best=0;int roles[16]{}; };
unordered_map<U,Info> local[5];unordered_map<U,B> acts[5];
int tag(int c){return pc(c)>MAXC?0:c;}
U hcode(int m,int v,int sl,int C,int act=0){
 return mix(v+32*(pc(m)+8*pc(m&C)+64*!!(m&sl)+128*pc(m&act)));
}
U initcode(int sl,int C, int act=0){return mix(300000+pc(C)+8*!!sl+16*pc(C&act)+128*!!(act&sl));}

int edges[20];int repeat5=0;
void dfs(const Board&p,int sleep,int cone,const Small&b,int depth=0){
 assert(3*depth<=4*n*(n-1)+3);
 calls++;
 if(n==3&&depth==5&&edges[4]==edges[3]){
    assert(sleep && cone && pc(cone)==1);
    repeat5++;
 }
 int c=tag(cone?cone|sleep:0);
 U h=initcode(sleep,c),code=0;
 for(int m=1;m<=full;m++)if(b.row[m]){assert(b.row[m]<16);h+=hcode(m,b.row[m],sleep,c);code|=U(b.row[m])<<(4*(m-1));}
 code|=(U(c)<<60); // sleep bit encoded by separate table
 static unordered_map<U,Info> boards[5][16];
 auto& tab=boards[n][sleep];
 auto [it,first]=tab.try_emplace(code);auto& rec=it->second;
 auto&e=local[n][h].best;e=max(e,b.v[full]>>!!sleep);
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
   int mask=(1<<i)+(1<<j),is=!!(sleep&mask);
   if(is&&cone&&(pc(cone)==1||!(cone&mask)))continue;
   auto push=[&](const Board&q,int kind,int out){
      if(!(rec.roles[mask]>>kind&1)){
         rec.roles[mask]|=1<<kind;
         U z=initcode(sleep,tag(cone?cone|sleep:0),mask);
         for(int m=1;m<=full;m++)if(b.row[m])z+=hcode(m,b.row[m],sleep,tag(cone?cone|sleep:0),mask);
         acts[n][z]|=1<<kind;
      }
      Small c{};c.row[mask]=1;
      for(int m=0;m<=full;m++){
        int z=m&mask?m|mask:m;
        if(pc(z)<=KEEP)c.row[z]+=b.row[m];
        c.v[m]=b.v[m&~mask];
        if((m&mask)==mask)c.v[m]=mul(kind,b.v[m])+term(kind,c.v[m]);
      }
      int r=kind?mask&~out:(cone&mask?cone|mask:cone);
      edges[depth]=mask;if(n==3&&depth==4&&edges[4]==edges[3])assert(kind==1);dfs(q,out,r,c,depth+1);
   };
   for(int f:{0,1}){
     Board q=p;
     q[2*i+1]=p[2*j+f];q[2*j]=p[2*i+1];q[2*j+1]=p[2*j+1-f];
     auto r=q;
     bool x=good(q[2*i],q[2*i+1]),y=good(r[2*j],r[2*j+1]);
     if(x&&y){
        auto z=q;z[2*j]=r[2*j];z[2*j+1]=r[2*j+1];push(z,is?2:0,is?0:sleep);
     }
     if(is){if(x)push(q,3,1<<j);if(y)push(r,3,1<<i);}
     if(!sleep&&(!cone||(mask&cone))){
        if(x)push(q,1,1<<j);
        if(y)push(r,1,1<<i);
     }
   }
 }
}
void physical(){
 calls=0;
 for(int u:{0,1}){
   Board p{};
   for(int i=0;i<2*n;i++)p[i]={i,(u&&i<2)?1<<i:3<<(i&~1)};
   Small b{};fill(b.v,b.v+16,256);
   dfs(p,u,0,b);
 }
 
 if(n==3)printf("five gates ending with repetition %d\n",repeat5);
 printf("physical %d %lld",n,calls);
 printf(" signatures=%zu moves=%zu",local[n].size(),acts[n].size());
 puts("");fflush(stdout);
}
Map image(const P&p){Map f{};for(int j=1;j<=full;j++)f[j]=f[j&(j-1)]|p[ix(j)];return f;}
// Labels in a shape are consecutive intact pairs of the newest layer,
// older intact pairs, then single labels. A plan in the new ordering
// points to all old source domains for a single layer update.
struct Plan{B d;B omit[16];int z;};
struct Op{
 int next,k,mask;P a; Map perm,dep;vector<Plan>plans;
};
struct Shape{
 vector<int> blocks,u; int active,paired;Map whole;int label[8],beg[8],end[8];bool built=false;deque<Op> ops;
};
Shape shapes[32];
int shape(int p,int q){return p*5+q;}
Shape& get(int h){
 Shape&s=shapes[h];
 if(!s.u.empty())return s;
 int p=h/5,q=h%5,idx=0;
 s.active=p?(1<<(2*p))-1:full;
 for(int w:{p,q,n-2*p-2*q}){
    int first=s.blocks.size();
    for(int j=0;j<w;j++)s.beg[first+j]=first,s.end[first+j]=first+w;
    int width=(first<p+q?2:1);
    for(int j=0;j<w;j++){
       int m=((1<<width)-1)<<idx;
       if(width==2)s.paired|=1<<idx;
       for(int a=0;a<width;a++)s.label[idx++]=s.blocks.size();
       s.blocks.push_back(m);
    }
 }
 assert(idx==n);
 for(int j=0;j<=full;j++){
   int d=0;for(int a:s.blocks)if((j&a)==a)d|=a;
   s.whole[j]=d;if(j==d)s.u.push_back(d);
 }
 return s;
}
void gen(Shape&s,vector<int>&aux,int mask,int low){
 if(mask){
   auto&o=s.ops.emplace_back();o.mask=mask;o.k=aux.size();copy(aux.begin(),aux.end(),o.a.begin());
   auto b=aux;
   for(int x:s.blocks)if(pc(x&~mask)==2)b.push_back(x);
   o.next=shape(aux.size(),b.size()-aux.size());auto &ns=get(o.next);
   for(int x:s.blocks)if(pc(x&~mask)==1)b.push_back(x&~mask);
   P p{},d{};int l=0;
   for(int x:b)for(int j=x;j;j&=j-1)p[ix(j)]=1<<l++;
   o.perm=image(p);
   for(int i=0;i<n;i++){
     int a=1<<i;for(int z:aux)if(a&z)a=z;
     d[i]=o.perm[a];
   }
   o.dep=image(d);
   for(int m=0;m<=full;m++)if(o.perm[m]==ns.whole[o.perm[m]]){
      auto&pl=o.plans.emplace_back();pl.d=o.perm[m];pl.z=0;
      int h=0;for(int i=0;i<o.k;i++)if(o.a[i]&m)h|=1<<i;
      for(int a=h;;a=(a-1)&h){
         int x=m;for(int j=a;j;j&=j-1)x^=o.a[ix(j)];
         pl.omit[pl.z++]=s.whole[x];
         if(!a)break;
      }
   }
 }
 for(int x=1;x<=full;x++)if(pc(x)==2&&(x&s.active)&&!(x&mask)&& !((x>>1)&~(x|mask)&s.paired)){
    int code=0;for(int j=x;j;j&=j-1)code+=1<<(3*s.label[ix(j)]);
    if(code<low)continue;
    aux.push_back(x);gen(s,aux,mask|x,code);aux.pop_back();
 }
}
struct Arc{int j;int pi;const Op* o;int type,mark;};
struct State{Key k;bool built=false;vector<Arc>out;vector<int> clips;};
deque<State>states;unordered_map<Key,int>ids;
int id(const Key&k){auto[i,b]=ids.emplace(k,ids.size());if(b)states.emplace_back().k=k;return i->second;}
unordered_map<U,int>pmids;deque<Map>pm;
int permid(const P&p){
 U a=0;for(int j=0;j<n;j++)a=a*256+p[j];
 auto [it,f]=pmids.emplace(a,pmids.size());
 if(f)pm.push_back(image(p));return it->second;
}
// Signature ties may cause extra states. Identity of stored keys is
// tested with the complete sorted list of principal support masks.
int canon(const Op&o,Key&k,int sl,int col,const V&v,int*ms,int cnt){
 auto&s=get(o.next);U c[8]{};int l=s.blocks.size();pair<U,int>b[8];
 for(int i=0;i<cnt;i++){
    int m=ms[i];U h=hashw(m,v[m],sl);
    for(int a=m;a;a&=a-1)c[s.label[ix(a)]]+=h;
 }
 for(int j=col;j;j&=j-1)c[s.label[ix(j)]]+=mix(8383);if(sl)c[s.label[ix(sl)]]=0;
 for(int i=0;i<l;i++)b[i]={c[i],i};
 for(int j=0;j<l;j=s.end[j])if(s.end[j]>j+1)sort(b+j,b+s.end[j]);
 P p{};int at=0;
 for(int j=0;j<l;j++)for(int a=s.blocks[b[j].second];a;a&=a-1)p[ix(a)]=1<<at++;
 int pi=permid(p);auto&f=pm[pi];
 int r[256];for(int i=0;i<cnt;i++)r[i]=f[ms[i]]*256+v[ms[i]];
 sort(r,r+cnt);k.resize(4+2*cnt);k[0]=o.next;k[1]=0;k[2]=f[sl];k[3]=f[col];
 for(int i=0;i<cnt;i++)k[4+2*i]=r[i]>>8,k[5+2*i]=r[i];
 return pi;
}
// Key header: shape, repeated-pair flags, idle slot, latest exceptional
// principal support if known. Then sorted (support,count) pairs.
long long arcs=0;
U status(const Key&k,int d,int a=0){
   int sl=B(k[2])&d,C=B(k[3]);if(C&~d)C=0;
   U sig=initcode(sl,C,a);
   for(int j=4;j<int(k.size());j+=2){
      int m=B(k[j]);if(!(m&~d))sig+=hcode(m,B(k[j+1]),sl,C,a);
   }
   return sig;
}
void build(int i){
 auto &q=states[i];if(q.built)return;q.built=true;
 auto &k=q.k;int h=k[0],sl=B(k[2]),C=B(k[3]);auto&s=get(h);
 if(!s.built){s.built=true;vector<int>e;gen(s,e,0,0);}
 V w{},v{};int ms[256],cnt=0;Key key;
 for(int j=4;j<int(k.size());j+=2)w[B(k[j])]=B(k[j+1]);
 for(int j=1;j<=full;j*=2)for(int m=0;m<=full;m++)if(m&j)w[m]+=w[m^j];
 int sb=sl?s.blocks[s.label[ix(sl)]]:0;
 // Each small filter in an old prefix can be placed last. Test every
 // next switch wholly inside it against the direct transition table.
 vector<int>triple;
 for(int d=1;d<=full;d++)if(pc(d)==3&&w[d]>=3&&pc(d&s.active)==2&&w[d&s.active]==2)triple.push_back(d);
 int allow[256];fill(allow,allow+256,15);
 for(int d=1;d<=full;d++)if(pc(d)<=4&&w[d]){
   if(!local[pc(d)].count(status(k,d))) return;
   if(w[d]<2)continue;
   for(int a=d;a;a=(a-1)&d)if(pc(a)==2&&(a&s.active)&&allow[a]){
      // In an intact pair the bit naming the sleeper can be swapped.
      if(pc(sb)==2&&(sb&a))continue;
      auto &t=acts[pc(d)];auto it=t.find(status(k,d,a));
      allow[a]&=it==t.end()?0:it->second;
   }
 }
 for(auto&o:s.ops){
   int newcan=0,endmark=-1;
   bool admissible=true;
   for(int j=0;j<o.k;j++){
      int a=o.a[j],a0=ix(a);
      for(int d:triple)if(!(a&~d)&&a!=(d&s.active))newcan|=1<<(2*j);
      if(a==(3<<a0)&&!(a0%2)&&(B(k[1])>>(a0/2)&1)){
         if(endmark!=-1)admissible=false;
         endmark=j;
      }
   }
   int who=-1;
   for(int j=0;j<o.k;j++){
      int a=o.a[j];
      if(!allow[a])admissible=false;
      if(!(allow[a]&1)){
         if(who!=-1)admissible=false;
         who=j;
      }
   }
   if(!admissible)continue;
   // At most one loss, transfer or repair occurs per layer. While the idle
   // slot still belongs to an intact pair, its partner must move first.
   auto use=[&](int mark,int type){
      if(endmark!=-1&&(mark!=endmark||type!=1))return;
      if(who>=0&&mark!=who)return;
      if(type&&!(allow[o.a[mark]]>>type&1))return;
      int mnew=(type&1)?1<<(2*mark):type?0:sl?o.perm[(sb&~o.mask)&-(sb&~o.mask)]:0;
      int cnew=type?3<<(2*mark):tag(o.dep[C]);
      auto bump=[&](int a,int z){
         if(pc(a)>KEEP)return;
         if(!v[a])ms[cnt++]=a;
         v[a]+=z;
      };
      for(int j=4;j<int(k.size());j+=2)bump(o.dep[B(k[j])],B(k[j+1]));
      for(int j=0;j<o.k;j++)bump(3<<(2*j),1);
      bool ok=true;
      for(int j=0;j<cnt;j++){
        int a=ms[j],ss=mnew&a,cc=(cnew&~a)?0:cnew;
        U sig=initcode(ss,cc);
        for(int b=a;b;b=(b-1)&a)if(v[b])sig+=hcode(b,v[b],ss,cc);
        if(!local[pc(a)].count(sig)){ok=false;break;}
      }
      if(ok){
        int pi=canon(o,key,mnew,cnew,v,ms,cnt);
        int flag=0;
        for(int d=pm[pi][newcan];d;d&=d-1)flag|=1<<(ix(d)/2);
        key[1]=flag;int target=id(key);q.out.push_back({target,pi,&o,type,mark});arcs++;
      }
      while(cnt)v[ms[--cnt]]=0;
   };
   if(!sl){
     use(-1,0);
     for(int j=0;j<o.k;j++)if(!C||(C&o.a[j]))use(j,1);
   }else{
     if(sb&~o.mask)use(-1,0);
     if(pc(sb)==1)for(int j=0;j<o.k;j++)if((sb&o.a[j])&&(!C||(o.a[j]&C&~sb))){use(j,2);use(j,3);}
   }
 }
}
// Clip to the proper-domain tables, then store the full upper bound
// at this signature for use in the next width.
void finish(State&q,V&v){
 auto&k=q.k;int h=k[0],sl=B(k[2]),C=B(k[3]);auto&s=get(h);
 if(q.clips.empty()){
    for(int a:s.u){
       int r=pc(a),v=256;
       if(r==n)v=10000000; // above the elementary width-four bound
       else if(r>1){
         if(r<=4){
             auto &l=local[r];auto it=l.find(status(k,a));v=it==l.end()?0:it->second.best;
         }else{
             auto&l=limits[r];auto it=l.find(status(k,a));v=it==l.end()?0:it->second;
         }
         if(a&sl)v*=2;
       }
       q.clips.push_back(v);
    }
 }
 int j=0;for(int m:s.u)v[m]=min(v[m],q.clips[j++]);

}
// Precompute coefficients indexed by number of disjoint selected switches.
using T=uint32_t;
vector<T*>raw[115];vector<int> reached[115];deque<vector<T>> mem[115];V ord[32];
T* box(int t,int id){
 if(id>=int(raw[t].size()))raw[t].resize(states.size());
 auto&r=raw[t][id];
 if(!r){
    int h=states[id].k[0];auto&s=get(h);
    r=mem[t].emplace_back(s.u.size()+KK).data();reached[t].push_back(id);
    if(!ord[h][full]){int j=0;for(int m:s.u)ord[h][m]=j++;}
 }
 return r;
}
int value(const Plan&pl,const V&v,int type,int mark){
 // For omitted-set enumeration in descending subset order, the jth
 // entry includes exactly popcount(j) pairs kept in the source.
 static const int coef[]={256,192,144,108,81};
 int len=ix(pl.z),p=-1;
 if(mark>=0 && ((pl.d>>(2*mark))&1))p=pc(pl.d&((1<<(2*mark))-1))/2;
 U val=0;
 for(int j=0;j<pl.z;j++){
    int mult=coef[len-pc(j)];
    if(p>=0){
       if((j>>p)&1)mult=mul(type,mult);else if(type&1)mult=mult/3*2;
    }
    val+=U(mult)*v[pl.omit[j]];
 }
 return val>>8;
}
int simple(const Plan&pl,const V&v){
 static const int coef[]={256,192,144,108,81};
 int len=ix(pl.z);U val=0;
 for(int j=0;j<pl.z;j++)val+=U(coef[len-pc(j)])*v[pl.omit[j]];
 return val>>8;
}

// Refinement holds the suffix fixed and enumerates all incoming
// arcs with their remaining lower bound on the omission count.
struct Prev{int i;const Arc*e;};
vector<vector<Prev>>prevs;
vector<const Arc*> path;
long long nodes,leaves,subs;int depth,leafmax,minsource=100;
int upper(int i,int t,int k){
 auto& st=states[i];auto &s=get(st.k[0]);V v{};
 auto ptr=raw[t][i];assert(ptr);
 int j=0;for(int m:s.u)v[m]=ptr[j++];
 finish(st,v);v[full]=0;
 auto f=*max_element(ptr+j+k,ptr+j+KK);
 if(!f)return 0;
 for(auto it=path.rbegin();it!=path.rend();it++){
    auto&e=**it;auto&o=*e.o;auto &z=pm[e.pi];
    V w{};int sl=!!states[e.j].k[2];
    for(auto&p:o.plans)w[z[p.d]]=e.type?value(p,v,e.type,e.mark):simple(p,v);
    f+=w[full]>>sl;w[full]=0;
    finish(states[e.j],w);v=w;
 }
 return f;
}
void verify(int i,int t,int k){
 minsource=min(minsource,t);
 assert(t>=43);nodes++;depth=max(depth,int(path.size()));
 int v=upper(i,t,k);
 if(v<=190112){leafmax=max(leafmax,v);leaves++;return;}
 if(++subs%20000==1||t<=24)fprintf(stderr,"n %lld s %lld v%d t%d k%d dep%d\n",nodes,subs,v,t,k,int(path.size()));
 assert(t>=47&&nodes<500000000);
 int cnt=0;
 for(auto&a:prevs[i]){
    int r=t-a.e->o->k;
    if(a.i>=int(raw[r].size())||!raw[r][a.i])continue;
    path.push_back(a.e);verify(a.i,r,max(0,k-(a.e->type&1)));path.pop_back();cnt++;
 }
 assert(cnt);
}

int main(){
 for(n=2;n<=8;n++){
   full=(1<<n)-1;
   if(n<=4){physical();continue;}
   for(auto&s:shapes)s=Shape{};
   states.clear();ids.clear();pm.clear();pmids.clear();arcs=0;
   for(auto&m:ord)m.fill(0);
   for(int i=0;i<=1;i++){
     Key k(4,0);k[2]=i;
     auto v=box(0,id(k));fill(v,v+full+1,256);v[full+1+i]=256>>i;
   }
   int bud=n==8?75:(cap(n)*2+3)/3;
   for(int t=0;t<=bud;t++){
      vector<int>badkeys;int best[KK]{},bad=0,high=0,live=0;long long tr=0;
      for(int i:reached[t]){
         auto &st=states[i];int h=st.k[0],sl=!!st.k[2];auto&s=get(h);
         V v{};auto ptr=raw[t][i];int j=0;
         for(int m:s.u)v[m]=ptr[j++];
         finish(st,v);
         auto b=ptr+j;
         int L=n<8?max(0,2*t-cap(n)):max(2,2*t-111);
         int ans=0,sup=0;
         for(int a=0;a<KK;a++){
            if(b[a]){sup=max(sup,int(b[a]));best[a]=max(best[a],int(b[a]));}
            if(a>=min(L,KK-1))ans=max(ans,int(b[a]));
         }
         if(n<8)assert(sup<=150000);
         if(!sup)continue;
         live++;
         if(n<8&&ans){
            auto&k=st.k;
            auto&x=limits[n][status(k,full)];x=max(x,ans);
         }
         high=max(high,ans);
         if(ans>190112){bad++;badkeys.push_back(i);}
         if(t==bud)continue;
         build(i);v[full]=0;
         for(auto&e:st.out){
            auto&o=*e.o;int r=t+o.k;
            if(r>bud)continue;
            tr++;
            auto ptr=box(r,e.j);auto&z=pm[e.pi];auto&loc=ord[o.next];
            // The full coordinate is kept as V, while proper domains
            // use E, so the full update just adds the contribution
            // from proper domains divided by the new normalization.
            int added=0;
            for(auto&p:o.plans){
               auto&d=ptr[loc[z[p.d]]];
               int y=e.type?value(p,v,e.type,e.mark):simple(p,v);
               assert(0<=y&&y<=4200000);
               if(p.d==full)added=y>>!!states[e.j].k[2];
               else d=max(d,T(y));
            }
            auto *dst=ptr+loc[full]+1;
            for(int a=0;a<KK;a++)if(b[a]){
               auto &q=dst[min(a+(e.type&1),KK-1)];
               q=max(q,b[a]+added);
            }
         }
      }
      printf("%d %3d %d %zu %lld %lld %d %d",n,t,live,states.size(),arcs,tr,high,bad);
      for(int i=0;i<KK;i++)printf(" %d",best[i]);
      puts("");fflush(stdout);
      if(n<8||t<43||t>59){mem[t].clear();reached[t].clear();raw[t].clear();}
      if(n==8&&!badkeys.empty()){
        assert(t>=47 && t<=59);
        if(prevs.empty()){
           prevs.resize(states.size());
           for(int p=0;p<int(states.size());p++)for(auto &a:states[p].out)prevs[a.j].push_back({p,&a});
        }
        for(int i:badkeys)verify(i,t,max(2,2*t-111));
        printf("verified %lld %lld %lld %d %d %d\n",nodes,subs,leaves,depth,minsource,leafmax);fflush(stdout);
      }
      if(t==59)for(int a=43;a<=59;a++){mem[a].clear();raw[a].clear();reached[a].clear();}
   }
 }
 puts("ordered omissions with transfers verified");
}
