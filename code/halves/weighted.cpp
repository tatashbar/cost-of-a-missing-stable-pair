#include <intrin.h>
static long long muldiv_msvc(long long a,long long b,long long c){long long hi;long long lo=_mul128(a,b,&hi);long long rem;return _div128(hi,(unsigned long long)lo,c,&rem);}
// Microsoft C++ form (cl /std:c++20 /O2 /EHsc /FI..\compat.h weighted.cpp); the source form with __int128 builds with g++.
// Tests a connected set of absent visits spanning all active swaps.
// Columns: swaps, passing diagrams, connected sets, failures,
// largest coefficient ratio to the unmarked filled value in millionths.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
using U=uint64_t;
constexpr int MAXM=12;
int M,ind[MAXM],out[MAXM],src[MAXM],dst[MAXM],hi[MAXM],lo[MAXM],ht[MAXM],es[24];
long long dags,tested,failed,worst;
inline int bc(int a){return __builtin_popcount(a);}
inline int low(int a){return __builtin_ctz(a);}
constexpr int cap(int n){return n==3?2:n*(n-1)/2;}
bool small(int b,int e){
 int m=bc(b),s=2*m-e;
 return s>=2&&m<=cap(s);
}
using Poly=array<long long,25>;
struct Term{int force,prefer,k,f,h; Poly pol;};
Poly mul(Poly v,int a,int b,int c=0){
 Poly z{};for(int j=0;j<25;j++)z[j]=a*v[j]+(j>0?b*v[j-1]:0)+(j>1?c*v[j-2]:0);
 return z;
}
void add(Poly &v,Poly z,int k){while(k-->0)z=mul(z,2,1);for(int j=0;j<25;j++)v[j]+=z[j];}

vector<int> ideals;
vector<Term> terms;
int cd[1<<MAXM];
void evaluate(int E){
 int X=(1<<M)-1;
 // Each closed vertex interval must be realizable on 2v-e men.
 for(int i=M-1;i>=0;--i){
  hi[i]=1<<i;
  for(int j=out[i];j;j&=j-1)hi[i]|=hi[low(j)];
  for(int j=i;j<M;++j)if(hi[i]>>j&1){
   int s=hi[i]&lo[j],e=0;
   for(int k=s;k;k&=k-1)e+=bc(ind[low(k)]&s);
   if(!small(s,e))return;
  }
 }
 // Enumerate all projected ideals and internal links.
 ideals.clear();int ee=0;
 for(int i=0;i<M;i++){
  src[i]=2-bc(ind[i]);dst[i]=2-bc(out[i]);
  for(int j=ind[i];j;j&=j-1)es[ee++]=(1<<i)|(j&-j);
 }
 assert(ee==E);int em=(1<<E)-1;
 for(int b=0;b<=X;++b){
  int u=0;
  for(int i=b;i;i&=i-1)u|=ind[low(i)];
  if((u&~b)==0)ideals.push_back(b);
 }
 for(int i=0;i<=X;++i){
   cd[i]=0;
   for(int j=0;j<E;j++)if(es[j]&i)cd[i]|=1<<j;
 }
 dags++;Poly full{},marks[24]{},beg[24]{},endd[24]{};
 terms.clear();
 // a is the ideal of full projected events, b that of all nonempty
 // events. Partial vertices s can be adjacent only on a blank edge.
 // prefer counts full-to-empty links. Polynomials are in t=x-1.
 // A lone partial vertex has weight 2+4t+t^2. Each larger component
 // has weight two times a factor 1+t for each source and sink.
 for(int a:ideals)for(int b:ideals)if((a&b)==a){
  int f=a,h=X^b,s=a^b;
  int force=em^cd[X^s],prefer=cd[f]&cd[h];
  int k=0;
  for(int i=f;i;i&=i-1)k+=dst[low(i)];
  for(int i=h;i;i&=i-1)k+=src[low(i)];
  Poly v{};v[0]=1;
  int open=s;
  for(int i=s;i;i&=i-1){
   int j=low(i),d=(!(ind[j]&s))+(!(out[j]&s));
   if(d==2){open^=1<<j;v=mul(v,2,4,1);}
   if(d==1)v=mul(v,1,1);
  }
  while(open){
   int t=open&-open,o=0;
   while(t!=o){o=t;for(int i=t;i;i&=i-1)t|=(ind[low(i)]|out[low(i)])&s;}
   open^=t;v=mul(v,2,0);
  }
  terms.push_back({force,prefer,k,f,h,v});
  if(!force){
   int r=k+bc(prefer);
   add(full,v,r);
   for(int j=0;j<E;j++)if(prefer>>j&1)add(marks[j],v,r);
   for(int j=0;j<M;j++){
    if(src[j]&&(h>>j&1))add(beg[j],v,r);
    if(dst[j]&&(f>>j&1))add(endd[j],v,r);
   }
  }
 }
 // All blank sets spanning a connected component.
 for(int z=0;z<=em;z++){
  if(bc(z)<M-1)continue;
  int q=1;
  for(int j=z;j;j&=j-1)if(es[low(j)]&q)q|=es[low(j)];
  int prev=0;
  while(prev!=q&&q!=X){
   prev=q;
   for(int j=z;j;j&=j-1)if(es[low(j)]&q)q|=es[low(j)];
  }
  if(q!=X)continue;
  tested++;
  Poly val{}, mb[24]{},ib[12]{},ob[12]{};
  for(auto &t:terms)if(!(t.force&~z)){
   int r=t.k+bc(t.prefer&~z);
   add(val,t.pol,r);
   for(int i=t.prefer&~z;i;i&=i-1)add(mb[low(i)],t.pol,r);
   for(int i=t.h;i;i&=i-1)if(src[low(i)])add(ib[low(i)],t.pol,r);
   for(int i=t.f;i;i&=i-1)if(dst[low(i)])add(ob[low(i)],t.pol,r);
  }
  // The marked term is zero on a blank edge. Check the discounted
  // inequality for every mark, including ends, and also no mark.
  for(int k=0;k<25;k++){
   long long m=0;
   for(int i=0;i<E;i++)m=max(m,marks[i][k]-mb[i][k]);
   for(int i=0;i<M;i++)m=max({m,beg[i][k]-ib[i][k],endd[i][k]-ob[i][k]});
   if(5*(full[k]-val[k])<m){
    if(failed++<5){printf("FAIL %d %lld %lld %lld k%d blank=%d ind=",M,val[k],full[k],m,k,z);for(int i=0;i<M;i++)printf("%d ",ind[i]);puts("");}
   }
   if(full[k]>0)worst=max(worst,muldiv_msvc(1000000,val[k],full[k]));
  }
 }
}
// Vertices in height order, sorting predecessors within each height.
// free marks vertices with a spare outgoing link, used counts edges.
void search(int i,int free,int used){
 if(i==M){
  if(used<2*M-12||used<M-1)return;
  evaluate(used);return;
 }
 if(2*i-used>12)return;
 for(int mask=free;;mask=(mask-1)&free){
  if(bc(mask)<=2){
   int next=free|(1<<i);
   ht[i]=0;lo[i]=1<<i;int E=0;
   for(int z=mask;z;z&=z-1){
    int j=low(z);
    ht[i]=max(ht[i],ht[j]+1);
    if(out[j])next^=1<<j;
    lo[i]|=lo[j];
   }
   bool ok=(!i||ht[i]>ht[i-1]||(ht[i]==ht[i-1]&&mask>=ind[i-1]));
   if(ok){
    ind[i]=mask;
    for(int z=lo[i];z;z&=z-1)E+=bc(ind[low(z)]);
    if(small(lo[i],E)){
     for(int z=mask;z;z&=z-1)out[low(z)]|=1<<i;
     search(i+1,next,used+bc(mask));
     for(int z=mask;z;z&=z-1)out[low(z)]^=1<<i;
    }
   }
  }
  if(!mask)break;
 }
}
int main(){
 for(M=2;M<=8;M++){
  dags=tested=failed=worst=0;
  search(0,0,0);
  printf("%d %lld %lld %lld %lld\n",M,dags,tested,failed,worst);fflush(stdout);
  if(failed)return 1;
  
 }
}
