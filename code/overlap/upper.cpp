// Exact order-eight backward search at costs 54 and 55, retaining 239--247.
// Compile with g++ -O3 -std=c++20 upper.cpp -o upper
// The included split16.cpp supplies the forward bounds and action tables.
#define main split16_main
#include "split16.cpp"
#undef main
#include <iostream>
#include <numeric>

namespace top_eight {
using Array=array<int,256>;
using Word=vector<int>;
using Perm=array<int,8>;
map<int,int> hist,possible,ordinary,proper;

// Recover a support sequence in the original labels from a fixed path.
Word support(){
 Perm names; iota(names.begin(),names.end(),0);
 Word out;
 for(auto it=path.rbegin();it!=path.rend();++it){
   auto&e=*it->e;int used=0,units=0;
   Perm next{};
   int group[256]{};
   for(int i=0;i<8;i++){
     // A singleton meets either no exchange or one entire new block.
     // Within the block, labels were assigned in increasing order.
     int q=e.forced[1<<i];assert(q&~used);
     int j=__builtin_ctz(q&~used);
     next[j]=names[i];used|=1<<j;
     group[q]|=1<<names[i];
   }
   for(int q=1;q<=255;q++)if(group[q]){
      assert(card(group[q])==card(q));
      if(card(q)>=2){out.push_back(group[q]);units+=card(q);}
   }
   assert(units==e.units&&used==255);
   names=next;
 }
 return out;
}

// Count ideals by deciding each event. Once a man has been in an omitted
// event he cannot appear in another included event. A final omitted mask
// avoiding T is precisely a decision pattern meeting the boundary demand T.
Array filters(const Word&word){
 Array a{};a[0]=1;
 for(int b:word){
   Array y{};
   for(int i=0;i<256;i++){
     y[i|b]+=a[i];
     if(!(i&b))y[i]+=a[i];
   }
   a=y;
 }
 for(int j=1;j<256;j*=2)for(int i=1;i<256;i++)if(i&j)a[i]+=a[i^j];
 return a;
}

int active_cost;
void verify_root(int upper){
 auto w=support(); auto a=filters(w); int v=a[255];
 assert(v<=upper);
 if(v<239)return;
 ++hist[v];
 if(v<248){
  cerr<<active_cost<<" "<<v<<" ";
  for(int p:w)cerr<<p<<" ";
  cerr<<endl;
 }
}
void search(int t,int code,const Node&n){
 ++visited;Values v=n.v;
 for(auto j=path.rbegin();j!=path.rend();++j)v=forward(v,*j);
 if(v.u[255]<239)return;
 if(t==0){verify_root(v.u[255]);return;}
 ++split;maxdepth=max(maxdepth,int(path.size()+1));
 for(auto&edge:incoming[code]){
   auto&e=*edge.e;int t0=t-e.units;
   if(t0<0)continue;
   for(auto&p:allnodes[t0][edge.c]){
      ++intersected;
      if(!hits(p.key,e,n.key))continue;
      ++parents;path.push_back({&e,&n.v});
      search(t0,edge.c,p);
      path.pop_back();
   }
 }
}
}
int main(){
 set<int>codes;
 for(width=5;width<=8;width++){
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
 for(int c:codes){
   close(c);
   for(const auto&e:actions(c)) incoming[e.groups].push_back({c,&e});
 }
 using namespace top_eight;
 for(int t:{54,55}){
   active_cost=t;
   for(int c:codes)for(auto&n:allnodes[t][c])search(t,c,n);
 }
 cout<<"visited "<<visited<<" split "<<split<<" inspected "<<intersected<<" predecessors "<<parents<<" depth "<<maxdepth<<endl;
 cout<<"score paths"<<endl;
 assert((hist==map<int,int>{{240,600},{241,164},{242,1056},{248,88}}));
 for(auto[v,c]:hist)cout<<v<<" "<<c<<endl;
 return 0;
}
