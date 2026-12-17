// Projection audit for weak comparison paths and transfer runs.
// g++ -std=c++20 -O3 -funsigned-char run_audit.cpp -o run_audit
// No input. Keep assertions enabled. Check the elementary gates
// of each transfer run against the single step used in the proof.
// Recompute all principal supports in every four-slot history and
// check each projection to two or three slots.
constexpr int MAXC=3;  // retain the latest exceptional support through this size
constexpr int KK=2;   // no repeated run / at least one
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
// Gate codes are 0 ordinary, 1 loss, 2 repair and 2*r+1 for r transfers.
int n,full;
U mix(U x){x^=x>>25;x*=0x9fb21c651e98df25ULL;x^=x>>37;x*=0xb9e3779b97f4a7c1ULL;return x^(x>>28);}
U hashw(int m,int t,int sleep){return mix(512*pc(m)+t);}
unordered_map<U,int> limits[9];
int cap(int p){return 2*p*(p-1);}
int mul(int t,int v){return t==1?2*v:t==2?v/2:v;}
int term(int t,int v){return (t>=3?t-1:3-(t&1))*v/4;}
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
unordered_map<U,Info> local[5];unordered_map<U,int> acts[5];
int tag(int c){return pc(c)>MAXC?0:c;}
U hcode(int m,int v,int sl,int C,int act=0){
 return mix(v+32*(pc(m)+8*pc(m&C)+64*!!(m&sl)+128*pc(m&act)));
}
U initcode(int sl,int C, int act=0){return mix(300000+pc(C)+8*!!sl+16*pc(C&act)+128*!!(act&sl));}

int edges[20];int types[20];int repeat5=0;int results[16]{};
int longest=0;
int mark[20]; long long repetitions,later;
long long states_tested, projections_tested, actions_tested;
void verify_domains(int depth,int sl,int cone,const Small& b){
   states_tested++;
   int support[20]{},cnt[16]{},Cfull=0;
   for(int i=0;i<depth;i++){
      int f=edges[i];
      for(int j=i+1;j<depth;j++)if(f&edges[j])f|=edges[j];
      support[i]=f;
      if(types[i])Cfull=f;
      cnt[f]++;
   }
   assert(Cfull==(cone?cone|sl:0));
   for(int f=0;f<=full;f++)assert(cnt[f]==b.row[f]);
   for(int d=1;d<full;d++)if(pc(d)>=2){
      ++projections_tested;
      // A nonempty filter on <=3 labels is necessarily a chain.
      int C=0,E=256;
      for(int i=0;i<depth;i++)if((support[i]&~d)==0){
         if(types[i])C=support[i];
         if(types[i]==0)E+=192;
         if(types[i]>=3)for(int j=1;j<types[i];j+=2)E+=128;
         if(types[i]==1)E=2*E+128;
         if(types[i]==2)E=(E/2)+192;
      }
      int c=tag(Cfull);
      if(c&~d)c=0;
      assert(tag(C)==c);
      assert(E==b.v[d]);
      int idle=sl&d;
      U sig=initcode(idle,c);
      for(int j=d;j;j=(j-1)&d)if(cnt[j])sig+=hcode(j,cnt[j],idle,c);
      auto it=local[pc(d)].find(sig);
      assert(it!=local[pc(d)].end());
      assert(it->second.best>=(E>>!!idle));
   }
}
void verify_action(int sl,int cone,const Small& b,int act,int kind){
    // Every two- or three-slot domain containing the next switch is tested.
    for(int rem=full^act; ; rem=(rem-1)&(full^act)){
      int d=rem|act;
      if(d!=full){
         int idle=sl&d,c=tag(cone?cone|sl:0);
         if(c&~d)c=0;
         U sig=initcode(idle,c,act);
         for(int j=d;j;j=(j-1)&d)if(b.row[j])sig+=hcode(j,b.row[j],idle,c,act);
         auto it=acts[pc(d)].find(sig);
         assert(it!=acts[pc(d)].end());
         assert((it->second>>kind)&1);
         actions_tested++;
      }
      if(!rem)break;
    }
}
void dfs(const Board&p,int sleep,int cone,const Small&b,int depth=0){
 assert(3*depth<=4*n*(n-1)+3);
 calls++;if(n==4)verify_domains(depth,sleep,cone,b);
 if(n==3&&depth==5&&edges[4]==edges[3]){assert(types[4]==1);
    results[types[4]]++;
    repeat5++;
 }
 longest=max(longest,depth);int c=tag(cone?cone|sleep:0);
 U h=initcode(sleep,c),code=0;
 for(int m=1,l=0;m<=full;m++)if(pc(m)>1){if(b.row[m]){assert(b.row[m]<32);h+=hcode(m,b.row[m],sleep,c);code|=U(b.row[m])<<l;}l+=5;}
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
      if(n==4)verify_action(sleep,cone,b,mask,kind); Small c{};c.row[mask]=1;
      for(int m=0;m<=full;m++){
        int z=m&mask?m|mask:m;
        if(pc(z)<=KEEP)c.row[z]+=b.row[m];
        c.v[m]=b.v[m&~mask];
        if((m&mask)==mask)c.v[m]=mul(kind,b.v[m])+term(kind,c.v[m]);
        if(kind>=3){
          int expected=b.v[m];
          for(int round=1;round<kind;round+=2)expected=(m&mask)==mask?expected+b.v[m&~mask]/2:b.v[m&~mask];
          assert(expected==c.v[m]);
        }
      }
      int r=kind?mask&~out:(cone&mask?cone|mask:cone);
            if(n==4){
          if(mark[depth]>>mask&1){
             assert(kind==1);
             ++repetitions;
             if(edges[depth-1]!=mask)++later;
          }
          int next=mark[depth]&(1<<(full^mask));
          for(int add=full^mask;add;add&=add-1){
             int d=mask|(add&-add),w=0;
             for(int q=d;q;q=(q-1)&d)w+=b.row[q];
             if(w>=3)next|=1<<mask;
          }
          mark[depth+1]=next;
      }
      edges[depth]=mask;types[depth]=kind;dfs(q,out,r,c,depth+1);
   };
   auto batch=[&](auto&& self,const Board& base,int len)->void{for(int f:{0,1}){
     Board q=base;
     q[2*i+1]=base[2*j+f];q[2*j]=base[2*i+1];q[2*j+1]=base[2*j+1-f];
     auto r=q;
     bool x=good(q[2*i],q[2*i+1]),y=good(r[2*j],r[2*j+1]);
     if(!len&&x&&y){
        auto z=q;z[2*j]=r[2*j];z[2*j+1]=r[2*j+1];push(z,is?2:0,is?0:sleep);
     }
     if(is){
        if(x){assert(len<4);push(q,3+2*len,1<<j);self(self,q,len+1);}
        if(y){assert(len<4);push(r,3+2*len,1<<i);self(self,r,len+1);}
     }
     if(!sleep&&(!cone||(mask&cone))){
        if(x)push(q,1,1<<j);
        if(y)push(r,1,1<<i);
     }
   }}; batch(batch,p,0);
 }
}
void physical(){
 calls=0;longest=0;
 for(int u:{0,1}){
   Board p{};
   for(int i=0;i<2*n;i++)p[i]={i,(u&&i<2)?1<<i:3<<(i&~1)};
   Small b{};fill(b.v,b.v+16,256);
   dfs(p,u,0,b);
 }
 
 if(n==3)printf("five gates ending with repetition %d\n",repeat5);
 printf("physical %d %lld",n,calls);
 if(n==3)for(int j=0;j<16;j++)if(results[j])printf(" type%d=%d",j,results[j]);
 printf(" depth=%d",longest);
 printf(" signatures=%zu moves=%zu",local[n].size(),acts[n].size());
 puts("");fflush(stdout);
}
int main(){
   for(n=2;n<=4;n++){
      full=(1<<n)-1;
      physical();
   }
   printf("verified %lld states, %lld projections, %lld proposed actions\n",states_tested,projections_tested,actions_tested);
   printf("repetition-forced losses %lld, including %lld nonconsecutive\n",repetitions,later);
}
