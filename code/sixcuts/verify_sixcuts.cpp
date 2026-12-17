// Exact verification of signed charges with credits at width six. Run from the folder sixcuts/main.
// g++ -O3 -std=c++17 ../verify_sixcuts.cpp -o verify_sixcuts && ./verify_sixcuts
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <map>
#include <string>
#include <vector>
using namespace std;
using Z=int64_t;
const int L=22;
const Z INF=1000000000000000LL;
constexpr Z SCALE=1000000000,LOSS=500,BIG=100*SCALE;
Z alpha[6],cap3,eta;
map<int,Z> credit;
Z offset(int k,int width){
    if(k==6)return 0;
    return k+width==6?alpha[k]:min<Z>(0,alpha[k]);
}
struct Price{Z p[4]{}, least=INF;bool ok=false;};
struct Table{
    Price row[9][L][7][11];
    Z unit,cap,best,deduction;
    Z group[9][4096]{};
    int w;
};
static Table tables[6];
int n,N,k,countT;
int pop(int z){return __builtin_popcount(z);}
int bit(int i){return 1<<i;}
int first(int z){return __builtin_ctz(z);}
// A base-eight multiset code counts supports of each size, with at most five members.
int atom(int s){assert(s>=2&&s<=5);return bit(3*(s-2));}
int tupleS[8];
void minimize(const Table& T,Price& r,int total,int size,int rem,int low,Z sum){
    if(!size){
        for(int mask=1;mask<bit(total);mask++){
            if(pop(mask)<2||pop(mask)>total-3)continue;
            int code=0;
            for(int z=mask;z;z&=z-1){
                int x=tupleS[first(z)];
                if(x==6){code=0;break;}
                code+=atom(x);
            }
            sum+=T.group[total][code];
        }
        if(total==6){
            int key=0;for(int i=5;i>=0;i--)key=10*key+tupleS[i];
            assert(credit.count(key));sum+=credit.at(key);
        }
        r.least=min(r.least,sum);return;
    }
    for(int i=low;i<=6 && i*size<=rem;i++){
        tupleS[size-1]=i;
        minimize(T,r,total,size-1,rem-i,i,sum+(i==6?0:r.p[i-2]));
    }
}
void readtable(Table& T,int w){
    T.w=w;
    T.unit=SCALE-LOSS;
    ifstream e("eta.txt");e>>eta;assert(e&&0<=eta&&eta<=T.unit);
    ifstream f("charges.txt");
    ifstream groups("groups.txt");
    ifstream c("credits.txt");
    c>>cap3>>alpha[3]>>alpha[4]>>alpha[5];
    assert(c&&cap3>0&&cap3<BIG);
    for(int i=3;i<=5;i++)assert(-BIG<=alpha[i]&&alpha[i]<=BIG);
    T.cap=cap3+LOSS;
    int key;Z value;
    while(c>>key>>value){
        assert(-BIG<=value && value<=BIG && !credit.count(key));
        credit[key]=value;
    }
    assert(c.eof()&&credit.size()==12);
    int dest;string digits;Z cost;
    assert(groups);
    while(groups>>dest>>digits>>cost){
        assert(dest>=5&&dest<=w&&digits.size()>=2&&(int)digits.size()<=dest-3);
        int code=0;
        for(char c:digits)code+=atom(c-'0');
        assert(cost<0&&cost>=-BIG&&!T.group[dest][code]);
        T.group[dest][code]=cost;
    }
    assert(groups.eof());
    int n0,w0,dim,k0,d,a,b,lines=0;
    while(f>>k0>>d>>a>>b){
        assert(4<=k0&&k0<=w&&d>=0&&d<L&&a>=0&&a<7&&b>=0&&b<11);
        auto &r=T.row[k0][d][a][b];
        assert(!r.ok);r.ok=true;
        for(auto &p:r.p){f>>p;assert(f&&p>=-BIG&&p<=BIG);}
        minimize(T,r,k0,k0,n,2,0);
        assert(r.least<INF);
        lines++;
    }
    assert(f.eof());
    int tests=0;
    for(int j=4;j<=w;++j)for(d=0;d<L-1;d++)for(a=0;a<7;a++)for(b=0;b<11;b++){
        auto &r=T.row[j][d][a][b];
        if(!r.ok)continue;
        for(int t=2;t<=5;t++){
            int u=a+(t==2),v=b+(t==3);
            if(u>=7||v>=11)continue;
            auto& h=T.row[j][d+1][u][v];
            if(!h.ok)continue;
            for(int s=max(3,7-t);s<=5;s++){
                assert(r.p[s-2]>=h.p[s-2]);tests++;
            }
        }
    }
    cout<<"n "<<n<<" width "<<w<<" rows "<<lines<<" inequalities "<<tests<<endl;
}
struct Signature{int d=0,a=0,b=0;
    void plus(int s){assert(s>=2&&s<=5);d++;a+=(s==2);b+=(s==3);}
};
struct Event{int mask,past,link,s;Signature local;};
struct State{
    int used=0,width=0;
    Signature sig;
    int seen[10]{},mate[10]{},past[10]{},sup[10]{};
    Event events[L]{};
    Z correction[6]{};
};
int active(int v,const State& h,const Event& e){
    int a=e.mask;
    for(int z=v&e.past;z;z&=z-1)a|=h.events[first(z)].mask;
    return pop(a);
}
int width(const State& h,int v){
    if(!v)return 0;
    int i=31-__builtin_clz(v),u=v^bit(i);
    return max(width(h,u),1+width(h,u&h.events[i].link));
}
using Code=array<int,4>;
// The last vector in each half indexes every antichain, including the empty one.
struct Half {
    int first;
    vector<Code> second;
    vector<pair<int,int>> groups;
    bool operator<(const Half& b) const {
        if(first!=b.first)return first<b.first;
        if(second!=b.second)return second<b.second;
        return groups<b.groups;
    }
};
int privateCode(const State& h,int set){
    int shared=0,all=0;
    for(int z=set;z;z&=z-1){
        int past=h.events[first(z)].past;
        shared|=all&past;all|=past;
    }
    int code=0;
    for(int z=set;z;z&=z-1)code+=atom(active(~shared,h,h.events[first(z)]));
    return code;
}
// Enumerate just the new antichains whose last member is the appended event.
void extend(State& h,int set,int available){
    while(available){
        int i=first(available);available&=available-1;
        int next=set|bit(i);
        int dest=k+pop(next),code=privateCode(h,next);
        for(int j=0;j<countT;j++)h.correction[j]+=tables[j].group[dest][code];
        int tail=available&h.events[i].link;
        if(tail)extend(h,next,tail);
    }
}
set<Half> halves;
void remember(const State& h){
    vector<Code> v;
    for(int i=0;i<h.sig.d;i++){
        auto& y=h.events[i];auto b=y.local;
        v.push_back({y.s,b.d,b.a,b.b});
    }
    sort(v.begin(),v.end());
    vector<pair<int,int>> g;
    for(int u=0;u<bit(h.sig.d);u++)if(pop(u)<=2 && width(h,u)==pop(u))
        g.emplace_back(pop(u),privateCode(h,u));
    sort(g.begin(),g.end());
    halves.insert(Half{h.width,v,g});
}
Price& at(Table& T,int j,int d,int a,int b){
    assert(d>=0&&d<L&&a>=0&&a<7&&b>=0&&b<11);
    auto &r=T.row[j][d][a][b];assert(r.ok);return r;
}
Z onehalf(Table& T,const Half& h,const Half& other){
    Signature z;
    for(auto row:other.second)z.plus(row[0]);
    Z total=0;
    for(auto [s,d,a,b]:h.second)
       total+=at(T,4,d+z.d,a+z.a,b+z.b).p[s-2];
    return total;
}
void join(){
    long long cases=0;
    for(auto& h:halves)for(auto& g:halves){
        if(h<g)break;
        cases++;
        for(int t=0;t<countT;t++){
            auto& T=tables[t];
            if(h.first+g.first>T.w-3)continue;
            Z sum=onehalf(T,h,g)+onehalf(T,g,h);
            for(auto [i,a]:h.groups)for(auto [j,b]:g.groups)
                if(i+j>=2)sum+=T.group[3+i+j][a+b];
            sum-=offset(3,h.first+g.first); T.best=max(T.best,sum);
            assert(sum<=T.cap);
        }
    }
    cout<<"five-label summaries "<<halves.size()<<" unions "<<cases<<endl;
}
bool separated(const State& h,int r){
    int x=6,y=6;
    for(int i=0;i<10;i++){
        int p=h.sup[i];
        if((p&r)&&(p&~r))return false;
        if(p&r)x=min(x,pop(p));else y=min(y,pop(p));
    }
    return x+y>5;
}
long long visited,pruned;
int cycleWords[L][6];
void visit(const State&,int,int);
void generate(const State& h,int lastSize,int lastMask,int length,
              int men,int used,int sup,int past){
    int *cyc=cycleWords[h.sig.d];
    int size=pop(sup);
    if(length>=2 && !(h.seen[cyc[length-1]]&bit(h.mate[cyc[0]]))
       && (size>lastSize || (size==lastSize && sup>=lastMask))){
        State g=h;
        int m=h.sig.d;
        g.used=used;g.sig.plus(size);assert(g.sig.d<=2*N);
        auto& x=g.events[m];
        x={men,past,(bit(m)-1)^past,size,{}};
        for(int i=0;i<length;i++){
            int p=cyc[i],q=cyc[(i+1)%length];
            g.mate[p]=h.mate[q];g.seen[p]|=bit(g.mate[p]);
            g.past[p]=past|bit(m);g.sup[p]=sup;
        }
        if(N==10&&size==5&&separated(g,sup)){pruned++;}
        else{
            if(n==16)g.width=max(h.width,1+width(h,x.link));
            for(int z=x.link;z;z&=z-1){
                auto& y=g.events[first(z)];
                x.local.plus(active(x.link,g,y));
                y.local.plus(active(y.link,g,x));
                y.link|=bit(m);
            }
            if(k && x.link)extend(g,bit(m),x.link);
            visit(g,size,sup);
        }
    }
    if(length==5 || (lastSize==5 && size==5 && sup<lastMask))return;
    for(int p=(length?cyc[0]+1:0);p<N && p<=used;p++){
        if(men&bit(p))continue;
        if(length && (h.seen[cyc[length-1]]&bit(h.mate[p])))continue;
        int u=sup|h.sup[p];if(pop(u)>5)continue;
        cyc[length]=p;
        generate(h,lastSize,lastMask,length+1,men|bit(p),used+(p==used),u,past|h.past[p]);
    }
}
void visit(const State& h,int lastSize,int lastMask){
    visited++;
    if(k==0)remember(h);
    else for(int t=0;t<countT;++t){
        auto& T=tables[t];
        if(k+h.width>T.w)continue;
        Z sum=h.correction[t];
        for(int i=0;i<h.sig.d;i++){
            auto& x=h.events[i];auto s=x.local;
            sum+=at(T,k+1,s.d,s.a,s.b).p[x.s-2];
        }
        sum-=offset(k,h.width);
        if(k==3){T.best=max(T.best,sum);assert(sum<=T.cap);}
        else{
            auto z=h.sig;
            assert(at(T,k,z.d,z.a,z.b).least>=T.unit+sum-(k==4?eta:0));
        }
    }
    generate(h,lastSize,lastMask,0,0,h.used,0,0);
}
void enumerate(int j,int r){
    k=j;N=r;visited=pruned=0;
    State h;
    for(int i=0;i<N;i++)h.sup[i]=h.seen[i]=bit(i),h.mate[i]=i;
    visit(h,2,0);
    cout<<"k "<<k<<" labels "<<N<<" words "<<visited<<" split "<<pruned<<endl;
}
int main(){
    n=16;countT=1;
    readtable(tables[0],6);
    enumerate(0,5);join();
    for(int j=6;j>=3;--j)enumerate(j,n-2*j);
    cout<<"direct tests passed, max triple charge after credit "<<tables[0].best<<" <= "<<tables[0].cap<<endl;
}
