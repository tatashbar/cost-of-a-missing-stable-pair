// Equality and high-count shape classification at order eight.
// Compile with g++ -O3 -std=c++20 shapes.cpp -o shapes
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

int xor4(int x){
 if(x==15)return 10;
 return ((x&3)==3||(x&12)==12)?2:1;
}
bool tree(const Array&a,bool exact){
 // Find a binary hierarchy giving all boundary entries except the empty demand.
 Perm p; iota(p.begin(),p.end(),0);
 do {
   if(p[0]!=0)break;
   if(p[2]>p[3]||p[4]>p[5]||p[6]>p[7]||p[4]>p[6])continue;
   Perm bit;for(int i=0;i<8;i++)bit[i]=1<<p[i];
   Array image{};bool ok=true;
   for(int i=1;i<255;i++){
     int j=image[i]=image[i&(i-1)]|bit[__builtin_ctz(i)];
     int q=xor4(i&15)*xor4(i>>4);
     if(q<a[j]||(exact&&q!=a[j])){ok=false;break;}
   }
   if(ok){
     if(!exact){
       // For a strict upper tree compare with three copies of that
       // tree on the other children of a size-sixteen bridge.
       int loss=0;
       for(int i=1;i<255;i++){
         int q=xor4(i&15)*xor4(i>>4);
         int d=255^i,l=xor4(d&15)*xor4(d>>4);
         loss+=(q-a[image[i]])*q*l*l;
       }
       assert(loss>=5040);
     }
     return true;
   }
 }while(next_permutation(p.begin(),p.end()));
 return false;
}

// In the two-man case there are two possible ways to identify the
// outgoing wires of an event with the incoming men. Try both assignments.
// The mask seen[i] travels with the man at position i.
long long steps=0;
bool realizable(const Word&w,int at,Perm partner,Perm seen){
 ++steps;
 if(at==(int)w.size())return true;
 int b=w[at];assert(card(b)==2);
 int i=__builtin_ctz(b),j=__builtin_ctz(b^(1<<i));
 if((seen[i]>>partner[j]&1)||(seen[j]>>partner[i]&1))return false;
 seen[i]|=1<<partner[j];seen[j]|=1<<partner[i];
 swap(partner[i],partner[j]);
 if(realizable(w,at+1,partner,seen))return true;
 swap(partner[i],partner[j]);swap(seen[i],seen[j]);
 return realizable(w,at+1,partner,seen);
}


using Dist=map<pair<int,int>,int>;
Dist shape_counts;
// Test incidence components at levels first,...,first+2 (0-based).
// At least one full round ensures every wire occurs in these levels.
bool two_fours(const vector<Word>&layers,int first){
 Perm comp;
 for(int i=0;i<8;i++)comp[i]=1<<i;
 for(int l=first;l<first+3;l++)for(int block:layers[l]){
   int u=0;
   for(int i=0;i<8;i++)if((block>>i)&1)u|=comp[i];
   for(int i=0;i<8;i++)if((u>>i)&1)comp[i]=u;
 }
 for(int v:comp)if(card(v)!=4)return false;
 return true;
}
int geometry(const Word&w,int cost){
 vector<Word>layers(7);
 Perm h{};
 for(int b:w){
    int l=0;
    for(int i=0;i<8;i++)if((b>>i)&1)l=max(l,h[i]);
    assert(l<=6);
    layers[l].push_back(b);
    for(int i=0;i<8;i++)if((b>>i)&1)h[i]=l+1;
 }
 int gap=0;
 for(int l=0;l<7;l++){
   int e=0;
   for(int b:layers[l]){
      assert((e&b)==0);
      e|=b;
   }
   if(e==255){
      assert(layers[l].size()==4);
      for(int b:layers[l])assert(card(b)==2);
   }else{
      assert(!gap && (l==0||l==6) && cost<56);
      assert(card(e)==cost-48 && layers[l].size()==3);
      gap=l+1;
   }
 }
 bool u=two_fours(layers,0),v=two_fours(layers,4);
 assert(u==v);
 if(cost==56){assert(gap==0);return u?0:8;}
 assert(gap && u);
 return gap;
}
int active_cost;
void verify_root(int upper){
 auto w=support(); auto a=filters(w); int v=a[255];
 assert(v<=upper);
 if(active_cost!=56){
    if(v<248)return;
    assert(v==248 && w.size()==27);
    int gap=geometry(w,active_cost);
    shape_counts[{active_cost,gap}]++;
    if(active_cost==54)assert(tree(a,true)==(gap==1));
    return;
 }
 assert(v>248);
 ++hist[v];
 assert(w.size()==28);
 for(int b:w)assert(card(b)==2);
 Perm identity,seen{};
 for(int i=0;i<8;i++){identity[i]=i;seen[i]=1<<i;}
 if(realizable(w,0,identity,seen)){
   cerr<<v<<" "; for(int p:w)cerr<<p<<" "; cerr<<endl;
   ++possible[v];bool ok=tree(a,true);
   int g=geometry(w,56);
   assert(ok==(g==0));
   shape_counts[{v,g}]++;
   if(ok)++ordinary[v];
   if(ok||tree(a,false))++proper[v];
 }
}
void search(int t,int code,const Node&n){
 ++visited;Values v=n.v;
 for(auto j=path.rbegin();j!=path.rend();++j)v=forward(v,*j);
 if(v.u[255]<(active_cost==56?249:248))return;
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
 for(int t:{54,55,56}){
   active_cost=t;
   for(int c:codes)for(auto&n:allnodes[t][c])search(t,c,n);
 }
 cout<<"visited "<<visited<<" split "<<split<<" inspected "<<intersected<<" predecessors "<<parents<<" depth "<<maxdepth<<endl;
 cout<<"score paths genuine ordinary dominated"<<endl;
 for(auto[v,c]:hist)cout<<v<<" "<<c<<" "<<possible[v]<<" "<<ordinary[v]<<" "<<proper[v]<<endl;
 cout<<"steps "<<steps<<endl;
 assert((hist==map<int,int>{{250,1483},{252,96},{254,216},{268,12}}));
 assert((possible==map<int,int>{{250,51},{252,0},{254,24},{268,12}}));
 assert((ordinary==map<int,int>{{250,27},{252,0},{254,24},{268,12}}));
 assert(proper==possible);

 cout<<"cost_or_count gap_or_nonsplit paths"<<endl;
 for(auto [k,f]:shape_counts)cout<<k.first<<" "<<k.second<<" "<<f<<endl;
 assert((shape_counts==Dist{{{54,1},12},{{54,7},24},{{55,1},4},{{55,7},48},
                          {{250,0},27},{{250,8},24},{{254,0},24},{{268,0},12}}));
 cout<<"classification passed"<<endl;
 return 0;
}
