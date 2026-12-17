// Rooted inclusive past generator.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_set>
using namespace std;
constexpr int R=10;
int budget=2,limit=7;
struct E{int a,b,mask;};
E event[R];
struct M{int v[16];};
int bit(int x){return 1<<x;}
int sz(int x){return __builtin_popcount(x);}
int first(int x){return __builtin_ctz(x);}
struct Sig{
 array<int,14> p{};
 bool operator==(const Sig&y)const{return p==y.p;}
};
struct hashSig{
 size_t operator()(const Sig&x)const{
   uint64_t t=0;for(auto q:x.p)t=63*t+q;
   return t;
 }
};
unordered_set<Sig,hashSig> summary;
long long cnt[R+1][5];
void note(int n,int extra){
 cnt[n][extra]++;
 int past[R],last[16]{},prev[16]{},lines[16]{},types[16]{};
 int dirty=0;
 for(int i=n-1;i>=0;i--){
    auto [a,b,m]=event[i];
    if(sz(m)>2)dirty|=bit(i);
    int p=bit(i);
    for(int k=m;k;k&=k-1)p|=last[first(k)];
    past[i]=p;
    int u=sz(prev[a]),v=sz(prev[b]),x=sz(lines[a])+1,y=sz(lines[b])+1;
    int flag=(p&dirty?1000:0)+(sz(m)>2?1000:0);int outa=v*20+y+flag,outb=u*20+x+flag;
    if(!i){
       assert(p==bit(n)-1&&a==0&&b==1);
       Sig s;
       s.p[0]=n;s.p[1]=sz(m)-2;s.p[2]=extra;
       if(sz(m)==2)for(int r=0;r<2;r++)if(last[r]){
           E e=event[first(last[r])];
           if(sz(e.mask)>2)s.p[13]=max(s.p[13],int(e.a==r||e.b==r?2:1));
       }
       for(int r=0;r<2;r++){
          int t=0;
          for(int k=(p-1)&~prev[r];k;k&=k-1){
             int d=sz(past[first(k)]&lines[r]);
             if(d)t+=1<<(3*(sz(lines[r])-d));
          }
          int j=3+5*r;
          s.p[j]=sz(prev[r]);s.p[j+1]=sz(lines[r])+1;s.p[j+2]=types[r];
          s.p[j+3]=r?outb:outa;
          s.p[j+4]=t;
       }
       summary.insert(s);
       return;
    }
    for(int z=m;z;z&=z-1)last[first(z)]=p;
    prev[a]=prev[b]=p;lines[a]|=bit(i);lines[b]|=bit(i);
    types[a]=outa;types[b]=outb;
 }
}
int path[16];
void layer(int d,int old,int seen,int slots,int used,M mate,int ex,int begin=0){
 if(used){
    note(d,ex);
    if(d==limit)return;
    layer(d,seen,seen,used,0,mate,ex);
 }
 
 for(int k=slots&~used;k;k&=k-1){
    int a=first(k);if(a<begin)continue;path[0]=a;
    auto choose=[&](auto self,int len,int avail,int next,int mask)->void{
        int z=path[len-1];
        if(len>=2&&!(mate.v[z]&bit(a))){
            M U=mate;
            int temp[16];
            for(int i=0;i<len;i++){
                temp[i]=path[i];
                int b=path[(i+1)%len];
                U.v[b]=mate.v[path[i]]|bit(b);
            }
            for(int i=0;i<(len==2?1:len);i++){
                event[d]={temp[i],temp[(i+1)%len],mask};
                layer(d+1,old,next,slots,used|mask,U,ex+len-2,a+1);
            }
            copy(temp,temp+len,path);
        }
        if(len==2+budget-ex)return;
        for(int q=avail|bit(next);q;q&=q-1){
            int b=first(q);
            if(mate.v[z]&bit(b))continue;
            path[len]=b;
            self(self,len+1,avail&~bit(b),next+(b==next),mask|bit(b));
        }
    };
    // Current cycle must not touch a smaller member of this preceding layer.
    choose(choose,1,(bit(old)-1)&~((bit(a)-1)&slots)&~used&~bit(a),seen,bit(a));
 }
}
int main(int argc,char**argv){
 assert(argc==3);limit=atoi(argv[1]);budget=atoi(argv[2]);
 assert((limit==7 && budget==2)||(limit==9 && budget==0));
 for(int len=2;len<=2+budget;len++){
    M mat;
    for(int j=0;j<16;j++)mat.v[j]=bit(j)|(j<len?bit((j+len-1)%len):0);
    event[0]={0,1,bit(len)-1};
    note(1,len-2);
    layer(1,len,len,bit(len)-1,0,mat,len-2);
 }
 for(int i=1;i<=limit;i++){
    cerr<<i;for(int j=0;j<=budget;j++)cerr<<" "<<cnt[i][j];cerr<<endl;
 }
 cerr<<summary.size()<<endl;
 for(auto&r:summary){for(int x:r.p)cout<<x<<" ";cout<<"\n";}
}
