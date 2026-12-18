// ./kernels > pending.txt 2> kernels.txt
#include<bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error This program requires assertions.
#endif
int bit[512];struct Op{int x,b;};int counts[28],c2[28];
vector<Op> hist;
int upper=24,lower=7;
void accept(int n,int cost);
void advance_kernel(int n,int j,int c,int x,int B,int nc);
// prev records the preceding layer, 256 for the first.
// layer records labels already used in this layer. debt records
// output ports whose next use must activate an internal cycle.
void dfs(int n,int active,int debt,int prev,int layer,int cost,int last,vector<int> groups){
 
 if(!debt&&!layer&&cost>=lower){++counts[cost];accept(n,cost);}
 if(cost+2>upper||cost+2*bit[debt]>upper)return;
 int avail=active&~layer;

 // masks activating one or two used active labels
 for(int h=avail;;h=(h-1)&avail){
  if(bit[h]<=2 && (prev==256||(h&prev))){
   int code=0;bool bad=false;
   for(int z:groups){
    int b=z&avail&h,o=z&avail&~h;
    if(b&&o&&(31-__builtin_clz(b))>__builtin_ctz(o))bad=true;
    code=3*code+bit[b];
   }
   if(!bad)
   for(int j=0;j<=8-n;j++){
    int f=((1<<j)-1)<<n;
    int mb=h|f, act=active|f;
    if(bit[mb]<2)continue;
    auto doit=[&](int x,int children){
      int order=256*code+2*j+(x!=0);if(order<last)return;int nc=cost+bit[mb]-(x!=0), nd=(debt&~mb)|children;
      if(nc>upper||nc+2*bit[nd]>upper)return;
      hist.push_back({x,mb});
      advance_kernel(n,j,cost,x,mb,nc);
      // Group free ports by last vertex and obligation.
      vector<int> ng;
      for(int z:groups)if(z&~(layer|mb))ng.push_back(z&~(layer|mb));
      int rem=layer|mb;for(auto it=hist.rbegin();rem;++it){int a=(it->b^it->x);if(a&nd)ng.push_back(a&nd);if(a&~nd)ng.push_back(a&~nd);rem^=it->b;}
      dfs(n+j,act^x,nd,layer|mb,0,nc,0,ng);
      if(nc<upper-1)dfs(n+j,act^x,nd,prev,layer|mb,nc,order,groups);
      hist.pop_back();
    };
    if(bit[h]==1&&j&&!(debt&h))doit(h,f);
    if(h==0)doit(f&-f,f^(f&-f));
    if(bit[h]>=1&&(bit[mb]==2||bit[h]==1)&&(!(h&debt)||bit[h]==1))doit(0,bit[mb]>2?f:0);
   }
  }
  if(!h)break;
 }
}
void go(){
 for(int i=0;i<512;i++)bit[i]=__builtin_popcount(i);
 dfs(0,0,0,256,0,0,0,{});

}

using Row=array<int,256>;
int off[10]={0,1,9,37,93,163,219,247,255,256};
Row sorted(Row v){Row w;int z[9];copy_n(off,9,z);for(int i=0;i<256;i++)w[z[bit[i]]++]=v[i];for(int k=0;k<9;k++)sort(w.begin()+off[k],w.begin()+off[k+1],greater<int>());return w;}
int m[]={1,1,2,3,10,20,48,96,268};
int b[9][9];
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
Row ma[26]; 
void get(){
 for(int i=0;i<=8;i++)for(int j=0;j<=i;j++)b[i][j]=j==0||j==i?1:b[i-1][j]+b[i-1][j-1];
 FILE*f=fopen("w8","rb");unsigned char buf[260];assert(f); int rows=0;
 while(fread(buf,260,1,f)){
  assert(buf[0]>=32&&buf[0]<=48&&!buf[3]);Row v;copy_n(buf+4,256,v.begin());auto w=sorted(v);++rows;
  for(int i=0;i<256;i++)ma[56-buf[0]][i]=max(ma[56-buf[0]][i],w[i]);
 }
 assert(feof(f)&&!ferror(f)&&rows==381647);fclose(f);
 for(int c=23;c>0;c--)for(int i=0;i<256;i++)ma[c][i]=max(ma[c][i],ma[c+1][i]);
}
// Source sizes are the exponents of a polynomial. At most 11 cycles,
// width at most 3 after the first retirement, hence at most 5*5*4=100
// ideals. Seven bits per coefficient suffice.
using Poly=unsigned long long;
Poly val[26][256];
int worst[26],bad[26];
const int cap[]={1,1,2,3,10,20,48,96,268};
void advance_kernel(int n,int j,int c,int x,int B,int nc){
 Poly*src=val[c],*dst=val[nc];
 int M=(1<<(n+j))-1;
 // In every block sharing a mask outside B, the least and greatest
 // intersections suffice. All other masks are set accordingly.
 for(int d=0;d<=M;d++) {
  int f=d&~B;
  Poly k=(d&x)?0:src[f];
  if((d&B)==B) k+=src[d&((1<<n)-1)]<<(7*j);
  dst[d]=k;
 }
}
void accept(int n,int cost){
 int t=1<<n;
 ++c2[cost];Row z{};int pos[9];copy_n(off,9,pos);
 const Row&q=ma[max(cost,16)];
 for(int d=0;d<t;d++)if(Poly f=val[cost][d]){
    int num=0,ind[9],cnt[9];
    while(f){
        int k=__builtin_ctzll(f)/7;
        ind[num]=k;cnt[num++]=(f>>(7*k))&127;
        f &= ~(127ULL<<(7*k));
    }
    for(int j=max(4-bit[d],0);j<=8-n;j++){
     int p=bit[d]+j,carry=0;
     for(int l=0;l<b[8-n][j];l++){
       int v=carry;
       for(int i=0;i<num;i++) v+=cnt[i]*q[off[ind[i]+j]+l];
       z[pos[p]++]=min(v,cap[p]);carry=max(0,v-cap[p]);
     }
    }
 }
 // Only 5,6 at the front of each group need sorting.
 sort(z.begin()+163,z.begin()+pos[5],greater<>());
 sort(z.begin()+219,z.begin()+pos[6],greater<>());
 int r=score(z);
 if(r>worst[cost]){worst[cost]=r;}
 if(r>0){
  bad[cost]++;
  cout<<cost<<" "<<r;
  for(auto [x,b]:hist) cout<<" "<<x<<" "<<b;
  cout<<"\n";
 }
}
int main(){
 ios::sync_with_stdio(false);
 for(int i=0;i<256;i++)bit[i]=__builtin_popcount(i);
 get();val[0][0]=1;fill_n(worst,26,-99999999);
 go();
 cerr<<"cost kernels forwarded largest_doubled_excess"<<endl;
 for(int i=lower;i<=upper;i++){
   assert(counts[i]==c2[i]);
   cerr<<i<<" "<<c2[i]<<" "<<bad[i]<<" "<<worst[i]<<endl;
 }
 cout.flush(); assert(cout);
}
