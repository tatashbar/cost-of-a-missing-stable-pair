// ./lift < pending.txt > lift.txt
// Reuse only the sorted-prefix tree, score and envelope reader.
#define main oldmain
#include "small.cpp"
#undef main
struct Graph{
 int deg[20]{},n=8,src[20]{},adj[20][20]{};
 void add(int from,int to){if(from<0)++src[to];else adj[from][to]++;deg[to]++;}
 void del(int from,int to){if(from<0)--src[to];else adj[from][to]--;deg[to]--;}
};
int mincost=16;
int pc(int x){return __builtin_popcount(x);}
int low(int x){return __builtin_ctz(x);}
long long tot[26],badc[26],leaf[26],prun[26];
int seenleaf=0;
int bound(Graph &g,int cost,int*up,int*dn){
 int terminals=0,lim=1<<g.n;
 for(int i=0;i<8;i++)if(dn[i]!=(1<<i)||g.deg[i]>1)terminals|=1<<i;
 int n=pc(terminals);

 // Remove isolated terminal vertices, process others by propagating each choice only when free.
 int seq[20],count=0;
 int live=terminals|(lim-256);
 while(live){
  int j=0;for(;j<g.n;j++)if((live>>j&1)&&!(dn[j]&live&~(1<<j)))break;
  assert(j<g.n);
  seq[count++]=j;live^=1<<j;
 }
 int ar[256][9]{},vis[256]{},ids[256],ni=0;
 auto rec=[&](auto&&self,int i,int fs,int ks)->void{
  if(i==count){
    int a=fs&255;
    if(!vis[a]++)ids[ni++]=a;
    assert(ks<=pc(a)); ++ar[a][ks];return;
  }
  int j=seq[i];
  self(self,i+1,fs|up[j],ks+g.src[j]);
  if(!(fs>>j&1))self(self,i+1,fs,ks);
 };
 rec(rec,0,0,0);
 int reserve=max(mincost,cost);
 auto fn=[&](const Row&q){
   Row z{};int pos[9];copy_n(off,9,pos);
   for(int i=0;i<ni;i++){
     int a=ids[i],d=pc(a);
     for(int r=max(0,4-d);r<=8-n;r++){
       int p=d+r;
       int carry=0;
       for(int l=0;l<b[8-n][r];l++){
          int v=carry;
          for(int k=0;k<=d;k++)if(ar[a][k])v+=ar[a][k]*q[off[k+r]+l];
          z[pos[p]++]=min(m[p],v);carry=max(v-m[p],0);
       }
     }
   }
   sort(z.begin()+163,z.begin()+pos[5],greater<int>());
   sort(z.begin()+219,z.begin()+pos[6],greater<int>());
   return score(z);
 };
 int r=fn(ma[reserve]);if(r<=0)return r;
 auto test=[&](auto&&self,int i)->bool{
  if(i<0||fn(tr[i].mx)<=0)return false;
  return tr[i].l<0||self(self,tr[i].l)||self(self,tr[i].r);
 };
 for(int t=reserve;t<=24;t++)if(test(test,rt[t]))return r;
 return 0;
}

void visit(Graph &g,int cost){
 ++tot[cost];
 int up[20]{},dn[20]{};
 for(int i=0;i<g.n;i++){
   up[i]=1<<i;
   for(int j=0;j<g.n;j++)if(g.adj[i][j])up[i]|=1<<j;
 }
 for(int i=0;i<g.n;i++)for(int j=0;j<g.n;j++)if((up[j]>>i)&1)up[j]|=up[i];
 for(int i=0;i<g.n;i++)for(int j=up[i];j;j&=j-1)dn[low(j)]|=1<<i;
 // Two cycles with two shared links and total arity at most five.
 int wit=0;
 for(int i=8;i<g.n;i++)for(int j=8;j<g.n;j++)if(g.adj[i][j]>=2&&g.deg[i]+g.deg[j]<=5)wit=(1<<i)|(1<<j);
 // Three cycles with at most three entering ports.
 if(!wit)for(int i=8;i<g.n;i++)for(int j=8;j<g.n;j++)if(i!=j&&up[i]>>j&1){
    int z=up[i]&dn[j];if(pc(z)!=3||(z&255))continue;
    int v=0;for(int k=z;k;k&=k-1){int a=low(k);v+=g.deg[a];for(int l=z;l;l&=l-1)v-=g.adj[a][low(l)];}
    if(v<=3)wit=z;
 }
 if(wit&&cost==24){prun[cost]++;return;}
 int val=bound(g,cost,up,dn);
 if(val<=0)return;
 ++badc[cost];
 if(!wit){
   ++leaf[cost];
   if(seenleaf++<30){cout<<"leaf "<<cost<<" "<<val;
   for(int i=0;i<g.n;i++){cout<<" "<<g.src[i]<<".";for(int j=0;j<g.n;j++)for(int u=0;u<g.adj[i][j];u++)cout<<char('a'+j);}cout<<endl;}
   return;
 }

 // Insert one incidence into an edge, preserving acyclicity.
 for(int a=-1;a<g.n;a++)for(int z=0;z<g.n;z++)if(a<0?g.src[z]:g.adj[a][z]){
   int where=(a>=0&&(wit>>a&1)&&(wit>>z&1))?(1<<g.n)-1:wit;
   where&=~(up[z]|(a>=0?dn[a]:0));
   for(int k=where;k;k&=k-1){
     int u=low(k);
     g.del(a,z);g.add(a,u);g.add(u,z);
     visit(g,cost+1);
     g.del(u,z);g.del(a,u);g.add(a,z);
   }
 }
}
int main(){
 for(int i=0;i<256;i++)bit[i]=pc(i);get();trees();
 long long input=0;string s;
 while(getline(cin,s)){
   istringstream f(s);int c,r,x,B;f>>c>>r;assert(f&&c>=7&&c<=24&&r>0);++input;int used=0;
   Graph g;int last[8];fill_n(last,8,-1);
   while(f>>x>>B){
      assert(B>0&&B<=255&&pc(B)>=2&&pc(x)<=1&&!(x&~B));used+=pc(B)-(x!=0);
      int v=x?low(x):g.n++;assert(v<20);
      for(int h=B;h;h&=h-1){int a=low(h);g.add(last[a],v);last[a]=v;}
   }
   for(int i=0;i<8;i++)if(!g.deg[i])g.add(last[i],i);
   assert(used==c);visit(g,c);
 }
 assert(cin.eof()&&input>0);cout<<"input "<<input<<endl;
 for(int i=7;i<=24;i++)cout<<i<<" nodes "<<tot[i]<<" bad "<<badc[i]<<" leaf "<<leaf[i]<<" pruned "<<prun[i]<<endl;
 assert(seenleaf==0);
 cout<<"All refinements certified."<<endl;
}
