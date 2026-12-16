// One incomplete interior round of seven swaps on sixteen strands.
// The two idle strands are carried unchanged as separate singleton ports.
#include <bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error Enable assertions
#endif
static_assert(sizeof(int)>=4);
using Map=array<unsigned short,512>;
using Row=array<int,9>;
using Key=array<unsigned short,24>;
using Val=array<int,512>;
int pc(int m){return __builtin_popcount(m);}
int first(int m){return __builtin_ctz(m);}
int len(int m){return pc(m&127)*2+pc(m&384);}
Map img(Row r){
   Map v{};for(int i=1;i<512;i++)v[i]=v[i&(i-1)]|r[first(i)];return v;
}
int internal(const Row&r,int set,int count){
 int t=0;for(int i=0;i<count;i++)if(r[i]&& (r[i]&set)==r[i])t++;
 return t;
}
enum Kind {START, ORD, INTO, FROM};
struct Step{
  int z; Map pred;Key prior{},seed{},add{},limit{};
};
struct Shape{
 Kind kind;int oldp,p,states; Row canonical{}, backward{};
 int inside[512]{},index[512];vector<int>closed;
 vector<int> blocks;vector<Map> stable,group;
 Map orbit;
 vector<Step> tr[4];
 map<Key,Val> curr,next;
};
vector<Shape> sh;
vector<int> types[4];
int paircount(int mask,int p){return pc(mask&((1<<p)-1));}
int bits(int p){return p==7?9:8;}
int total(int mask,int p){return p==7?len(mask):pc(mask)*2;}
void each_perm(int p,auto f){
 Row r{};for(int i=0;i<bits(p);++i)r[i]=1<<i;
 do{
  f(r);
  if(p==7){swap(r[7],r[8]);f(r);swap(r[7],r[8]);}
 }while(next_permutation(r.begin(),r.begin()+p));
}
void addshape(Kind kind,vector<int> series,int path){
 int id=sh.size();types[kind].push_back(id);sh.emplace_back();
 Shape&s=sh.back();s.kind=kind;
 s.p=kind==INTO?7:8;s.oldp=kind==FROM?7:8;s.states=1<<bits(s.p);
 fill(begin(s.index),end(s.index),-1);
 Row&r=s.canonical;
 if(kind==START)return;
 int start=0;
 for(int m:series){
  int all=((1<<m)-1)<<start;s.blocks.push_back(all);
  for(int i=0;i<m;i++)r[start+i]=(1<<(start+i))|(1<<(start+(i+1)%m));
  start+=m;
 }
 assert(start+path==8);
 if(kind==INTO){
    r[7]=1<<start;r[8]=128;
    for(int i=start;i<7;i++)r[i]=3<<i;
    s.blocks.push_back(511^((1<<start)-1));
 }else if(kind==FROM){
    for(int i=start;i<=7;i++)r[i]=(i==start?128:1<<(i-1))|(i==7?256:1<<i);
    s.blocks.push_back(255^((1<<start)-1));
 }
 for(int i=0;i<bits(s.p);++i)for(int j=0;j<bits(s.oldp);++j)
   if(r[i]>>j&1)s.backward[j]|=1<<i;
 for(int j=0;j<bits(s.oldp);++j)assert(pc(s.backward[j])==(j<s.oldp?2:1));
 Map im=img(r);
 for(int a=0;a<s.states;++a){
  s.orbit[a]=a;
  s.inside[a]=internal(s.backward,a,s.oldp);
  if(!a||total(a,s.p)>8||total(a,s.p)!=total(im[a],s.oldp))continue;
  assert(!(total(a,s.p)%2));
  s.index[a]=s.closed.size();s.closed.push_back(a);
 }
 assert(s.closed.size()<=12);
 Row old=s.backward;sort(old.begin(),old.begin()+s.oldp);if(s.oldp==7)sort(old.begin()+7,old.end());
 each_perm(s.p,[&](Row a){
   Row y{};for(int i=0;i<bits(s.oldp);i++){
     int t=s.backward[i]; y[i]=a[first(t)]|a[31-__builtin_clz(t)];
   }
   sort(y.begin(),y.begin()+s.oldp);if(s.oldp==7)sort(y.begin()+7,y.end());
   if(y!=old)return;
   Map f=img(a);bool fix=true;
   for(int m:s.blocks)if(f[m]!=m)fix=false;
   if(fix){
    s.stable.push_back(f);for(int j=0;j<s.states;++j)s.orbit[j]=min(s.orbit[j],f[j]);
   }
   // Retain all actions on closed components, with multiplicities harmless.
   bool straight=true;
   for(int b:s.blocks){
     if(kind!=ORD&&b==s.blocks.back()){if(b!=f[b])straight=false;continue;}
     for(int j=first(b)+1;j<first(b)+pc(b);j++)
       if(a[j]!=2*a[j-1])straight=false;
   }
   if(straight)s.group.push_back(f);
 });
 assert(!s.stable.empty()&&!s.group.empty());
}
void partitions(Kind kind,int rest,int bottom,vector<int> parts){
 if(!rest || (rest&&kind!=ORD))addshape(kind,parts,rest);
 for(int j=bottom;j<=rest-(kind!=ORD);j++){
  parts.push_back(j);partitions(kind,rest-j,j,parts);parts.pop_back();
 }
}
Row sorted(Row r,int p){
 sort(r.begin(),r.begin()+p);if(p==7)sort(r.begin()+7,r.end());return r;
}
map<Row,pair<int,Row>> labels[4];
void label(Kind k){
 for(int z:types[k]){
   auto&s=sh[z];each_perm(s.oldp,[&](Row a){
#ifdef FIX_IDLE_LABELS
     if(k==FROM && a[7]!=128)return;
#endif
     Row y{};for(int i=0;i<bits(s.p);i++){
      int t=s.canonical[i];y[i]=a[first(t)]|a[31-__builtin_clz(t)];
     }
     auto [p,ok]=labels[k].emplace(sorted(y,s.p),make_pair(z,y));assert(ok||p->second.first==z);
   });
 }
 cout<<"transition type "<<k<<" distinct maps "<<labels[k].size()<<endl;
}
void build(int source,Kind dest){
 Shape &s=sh[source];set<Row>seen;auto&ops=s.tr[dest];
 if(s.kind==INTO&&s.canonical[7]==s.canonical[8])return;
 for(auto&[sortkey,item]:labels[dest]){
   if(seen.count(sortkey))continue;
   if(dest==INTO&&item.second[7]==item.second[8])continue;
   if(dest==FROM&&find(item.second.begin(),item.second.end(),384)!=item.second.end())continue;
   auto&[z,r]=item;auto&d=sh[z];
   assert(d.oldp==s.p);
   // An idle strand cannot meet an output of the gap swap involving
   // the other man in its most recent swap.
   if(s.kind==INTO){
     bool bad=false;
     for(int v:r)if(v&384){
       int p=first(v),q=31-__builtin_clz(v);
       if(s.canonical[p]&s.canonical[q])bad=true;
     }
     if(bad)continue;
   }
   Step f{};f.z=z;f.pred=img(r);
   for(int i=0;i<s.closed.size();i++){
      int X=s.closed[i],b=total(X,s.p)/2;
      f.limit[i]=b*(2*b-1)-internal(r,X,d.p);
   }
   for(int i=0;i<d.closed.size();i++){
      int Y=d.closed[i],X=f.pred[Y];
      f.add[i]=paircount(Y,d.p)+(d.kind==INTO&&((Y&384)==384));
      f.prior[i]=s.index[X]+1;
      f.seed[i]=paircount(X,s.p)+s.inside[X]+(s.kind==INTO&&((X&384)==384));
   }
   if(s.kind==INTO){
     for(int v:r)for(int h=0;h<2;h++)if(v&(128<<h)) f.limit[18+h]=v;
   }
   if(s.kind==INTO){
     for(int h=0;h<2;h++){
        int other=s.backward[first(s.canonical[7+h])]^(128<<h);
        assert(pc(other)==1);
        for(int j=0;j<8;j++)if(r[j]&other)f.limit[20+h]|=1<<j;
     }
   }
   if(d.kind==FROM){
     // Choose the orientation of the canonical output path. If the old
     // idle strands were permuted, their companion masks must be permuted too.
     if(!(r[first(d.backward[7])]&128))swap(f.limit[20],f.limit[21]);
     for(int h=0;h<2;h++)assert(pc(f.limit[20+h])==2 && !(d.backward[7+h]&f.limit[20+h]));
   }
   if(d.kind==INTO){
     for(int i=0;i<s.closed.size();i++){
       int x=s.closed[i];
       for(int j=0;j<9;j++)if(r[j]&x)f.seed[12+i]|=1<<j;
     }
   }
   if(s.kind==FROM){
      // In a run that starts after the gap, its preceding charge must
      // also include the missing partnerships of the two idle endpoints.
      for(int i=0;i<d.closed.size();i++){
        int X=f.pred[d.closed[i]];
        if(!f.prior[i] && (X&s.backward[7]) && (X&s.backward[8]))f.seed[i]++;
      }
   }
   ops.push_back(f);

   for(auto&g:s.stable){
     Row y{};for(int j=0;j<bits(d.p);++j)y[j]=g[r[j]];
     seen.insert(sorted(y,d.p));
   }
 }
}
void push(const Val&v,Shape &d,const Map&pred,const Key&out){
 Val temp;int n=d.states;
 for(int j=0;j<n;++j)temp[j]=v[pred[j]];
 for(int b=1;b<(1<<d.p);b*=2)for(int i=0;i<n;i+=2*b)for(int j=i;j<i+b;j++)temp[j]+=temp[j+b];
 auto&w=d.next[out];for(int i=0;i<n;i++)w[i]=max(w[i],temp[i]);
}
bool bins=false;
void advance(Shape&s,Kind k){
 for(auto&[key,v]:s.curr)for(auto&op:s.tr[k]){
    bool ok=true;for(int i=0;i<s.closed.size();i++)if((key[i]%32)+(k==INTO&&((op.seed[12+i]&384)==384))>op.limit[i]){ok=false;break;}
    if(!ok)continue;
    if(s.kind==INTO && ((key[18]&op.limit[18])||(key[19]&op.limit[19])))continue;
    auto&d=sh[op.z]; Key out{};
    // On entering the incomplete round record the other ports forbidden
    // to each idle strand by saturated runs in the preceding prefix.
    if(d.kind==INTO)for(int i=0;i<s.closed.size();i++)if((key[i]%32)+((op.seed[12+i]&384)==384)==op.limit[i]){
          int mask=op.seed[12+i];
          for(int h=0;h<2;h++)if(mask&(128<<h))out[18+h]|=mask^(128<<h);
    }
    for(int i=0;i<d.closed.size();i++){
       int m=total(d.closed[i],d.p)/2;
       int a=op.add[i]+(op.prior[i]?key[op.prior[i]-1]:op.seed[i]);
       if(!op.prior[i] && s.kind==FROM){
        int X=op.pred[d.closed[i]];
        if(((X&s.backward[7])&&(X&key[20]))||((X&s.backward[8])&&(X&key[21])))a++;
       }
       // The low five bits store the charge. A higher tag is never used
       // to exclude a history. Test before tagging to avoid modular wrap.
       if((op.add[i]+(op.prior[i]?key[op.prior[i]-1]%32:op.seed[i]))>m*(2*m-1)){ok=false;break;}
       if(s.kind==FROM || s.kind==INTO){
           int X=op.pred[d.closed[i]];
           int b=s.kind==INTO?pc(X&384):int((X&s.backward[7])!=0)+int((X&s.backward[8])!=0);
           a= a%32+32*b;
       }
       if(d.kind==INTO)a+=32*pc(d.closed[i]&384);
       if(a%32>m*(2*m-1)){ok=false;break;}
       out[i]=a;
    }
    // Keep the two possible seats of that man's post-gap position.
    if(d.kind==FROM)for(int h=0;h<2;++h)out[20+h]=op.limit[20+h];
    // Further partition each state by the previous empty-demand bound.
    if(bins&&(d.kind==FROM||s.kind==FROM))out[22]=v[0]>>12;
    if(ok)push(v,d,op.pred,out);
 }
}
int sym(Shape&s){
 s.curr.clear();
 for(auto&[k,v]:s.next){
    if(s.kind==INTO||s.kind==FROM){
     for(auto&g:s.group)for(auto&f:s.stable){
        Key a{};a[22]=k[22];
        for(int j=0;j<s.closed.size();j++){int h=s.index[g[s.closed[j]]];assert(h>=0);a[h]=k[j];}
        if(s.kind==FROM){
          bool flip=f[g[s.backward[7]]]!=s.backward[7];
          for(int h=0;h<2;h++)a[20+(flip^h)]=f[g[k[20+h]]];
        }else for(int h=0;h<2;h++)a[18+first(f[g[128<<h]])-7]=f[g[k[18+h]]];
        if(s.kind==FROM)for(int h=0;h<2;h++)assert(pc(a[20+h])==2 && !(s.backward[7+h]&a[20+h]));
        auto&w=s.curr[a];for(int j=0;j<s.states;j++){auto i=f[g[j]];w[i]=max(w[i],v[j]);}
     }
     continue;
   }
   Key best;best.fill(255);vector<const Map*> ways;
    for(auto&g:s.group){
       Key a{};a[22]=k[22];
       for(int j=0;j<s.closed.size();++j){int h=s.index[g[s.closed[j]]];assert(h>=0);a[h]=k[j];}
       if(a<best){best=a;ways.clear();}if(a==best)ways.push_back(&g);
    }
    auto&w=s.curr[best];for(auto g:ways)for(int j=0;j<s.states;j++){
       int i=s.orbit[(*g)[j]];w[i]=max(w[i],v[j]);
    }
 }
 int result=0;
 for(auto&[k,v]:s.curr){
    for(int j=0;j<s.states;j++){if(s.kind!=INTO&&s.kind!=FROM){v[j]=v[s.orbit[j]];}assert(v[j]>=0&&v[j]<=4000000);}
    result=max(result,v[0]);
 }
 s.next.clear();return result;
}
void run(int gap){
 bins=(gap==7);
 Val firstv{};for(int j=0;j<256;j++)firstv[j]=1<<(8-pc(j));
 Kind old=START;
 for(int t=2;t<=15;t++){
   Kind ty=t==gap?INTO:(t==gap+1?FROM:ORD);
   int best=0,keys=0;
   if(t==2){
      for(int id:types[ty]){
         auto&d=sh[id];if(ty==INTO&&d.canonical[7]==d.canonical[8])continue;Map pred=img(d.canonical);Key k{};
         for(int i=0;i<d.closed.size();i++){
           int y=d.closed[i];k[i]=paircount(y,d.p)+pc(pred[y])+(ty==INTO&&((y&384)==384));
         }
         push(firstv,d,pred,k);
      }
   }else for(int id:types[old])advance(sh[id],ty);
   for(int id:types[ty]){best=max(best,sym(sh[id]));keys+=sh[id].curr.size();}
   cout<<gap<<" "<<t<<" "<<keys<<" "<<best<<endl;
   assert(keys>0);
   if(t==15)assert(best<=189989);
   old=ty;
 }
}
int main(){
 addshape(START,{},0);
 for(Kind k:{ORD,INTO,FROM}){partitions(k,8,2,{});label(k);}
 for(int i=1;i<sh.size();i++){
   auto&s=sh[i];if(s.kind==INTO)build(i,FROM);else{build(i,ORD);if(s.kind==ORD)build(i,INTO);}
 }
 cout<<"gap length keys upper"<<endl;
 for(int g:{7,8,2,3,4,11,6})run(g);
 cout<<"interior positions verified"<<endl;
}
