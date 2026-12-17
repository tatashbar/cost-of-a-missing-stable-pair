// Exact verification of signed charges for skipped labels and full cuts.
// g++ -O3 -std=c++17 verify_swaps.cpp -o verify_swaps && ./verify_swaps 1631
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace std;
using Z=int64_t;
const int L=22;
const Z INF=1000000000000000LL;
struct Price{Z p[4]{}, least=INF,bonus=0;bool ok=false;};
struct Table{
    int edge;Z slack[9]{},flat[9]{};Price* row[9][L][7][11][191][17]{};
    Price list[4096];
    Z unit,cap,best,deduction;
    Z group[9][4096]{};
    int w;
};
static Table tables[1];
int n,N,k;
int countT=0;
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
        r.least=min(r.least,sum);return;
    }
    for(int i=low;i<=6 && i*size<=rem;i++){
        tupleS[size-1]=i;
        minimize(T,r,total,size-1,rem-i,i,sum+(i==6?0:r.p[i-2])+(i==3?T.slack[total]:0));
    }
}
void readtable(Table& T,int w,string label){
    T.w=w;
    ifstream f("w"+label+".txt");
    ifstream groups("groups"+label+".txt");
    int dest;string digits;Z cost;
    assert(groups);
    while(groups>>dest>>digits>>cost){
        assert(dest>=5&&dest<=w&&digits.size()>=2&&(int)digits.size()<=dest-3);
        int code=0;
        for(char c:digits)code+=atom(c-'0');
        assert(cost<0&&cost>=-3000000000LL&&!T.group[dest][code]);
        T.group[dest][code]=cost;
    }
    assert(groups.eof());
    int n0,w0,dim,k0,d,a,b,e,c,lines=0;
    f>>n0>>w0>>dim>>T.cap>>T.unit;
    assert(f && n0==n && w0==w && dim==5 && T.unit>0 && T.unit<=10000000);
    {
        f>>T.deduction>>T.edge;assert(T.edge==0);
        for(int j=4;j<=7;j++){
            f>>T.slack[j]>>T.flat[j];
            assert(f&&T.slack[j]==0&&T.slack[j]<=3000000000LL&&T.flat[j]>=0&&T.flat[j]<=3000000000LL);
        }
        assert(T.flat[4]==0);
        assert(f&&T.deduction>0&&T.deduction<=3000000000LL);
    }
    while(f>>k0>>d>>a>>b>>e>>c){assert(e>=0&&e<=190);
        assert(4<=k0&&k0<=w&&d>=0&&d<L&&a>=0&&a<7&&b>=0&&b<11&&c>=0&&c<=16);
        auto &ptr=T.row[k0][d][a][b][e][c];assert(!ptr&&lines<4096);ptr=&T.list[lines];auto &r=*ptr;
        assert(!r.ok);r.ok=true;
        for(auto &p:r.p){f>>p;assert(f&&p>=-3000000000LL&&p<=3000000000LL);}
        f>>r.bonus;
        assert(f&&r.bonus>=0&&r.bonus<=3000000000LL);
        if(k0==4 || k0==8)assert(r.bonus==0);
        minimize(T,r,k0,k0,n,2,0);
        assert(r.least<INF);
        lines++;
    }
    assert(f.eof());
    int tests=0,bonus=0;
    for(int j=4;j<=w;++j)for(d=0;d<L-1;d++)for(a=0;a<7;a++)for(b=0;b<11;b++)for(e=0;e<=190;e++)for(c=0;c<=16;c++){
        auto ptr=T.row[j][d][a][b][e][c];
        if(!ptr)continue;
        auto &r=*ptr;
        for(int t=2;t<=5;t++){
            int u=a+(t==2),v=b+(t==3);
            if(u>=7||v>=11)continue;
            for(int f=e;f<=min(190,e+d);f++){
            int prev=d-(f-e);
            int eligible=t==2?a:t==3?a+b:t==4?a+b+c:d;
            if(prev<t-2||prev>t*(t-1)/2-1||prev>eligible)continue;
            if(c==16&&t==4)continue;
            auto hp=T.row[j][d+1][u][v][f][c+(t==4)];
            if(!hp)continue;
            auto &h=*hp;
            for(int s=max(3,7-t);s<=5;s++){
                for (int a0=2; a0<s && a0+t<=18-2*j; ++a0){
                    // Either the charge does not increase or the missing
                    // two-point transfer covers the whole increase.
                    assert(j<8);
                    assert(r.p[s-2]>=h.p[s-2]+T.group[j+1][atom(a0)+atom(t)]);
                    if(h.p[s-2]>r.p[s-2])bonus++;
                    tests++;
                }}
            }
        }
    }
    cout<<"n "<<n<<" width "<<w<<" rows "<<lines<<" inequalities "<<tests<<" compensated increases "<<bonus<<endl;
}
struct Signature{int d=0,a=0,b=0,e=0,c=0;
    void plus(int s){assert(s>=2&&s<=5);d++;a+=(s==2);b+=(s==3);c+=(s==4);}
};
struct Event{int mask,past,link,s;Signature local;};
struct State{
    int used=0,width=0,pairpay=0;
    Signature sig;
    int seen[10]{},mate[10]{},past[10]{},sup[10]{};
    Event events[L]{};
    int skip[L]{};
    Z correction[5]{};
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
using Code=array<int,6>;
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
map<Half,int> halves;
void remember(const State& h){
    vector<Code> v;
    for(int i=0;i<h.sig.d;i++){
        auto& y=h.events[i];auto b=y.local;
        v.push_back({y.s,b.d,b.a,b.b,b.e,b.c});
    }
    sort(v.begin(),v.end());
    vector<pair<int,int>> g;
    for(int u=0;u<bit(h.sig.d);u++)if(pop(u)<=2 && width(h,u)==pop(u))
        g.emplace_back(pop(u),privateCode(h,u));
    sort(g.begin(),g.end());
    int payment=h.pairpay;
    auto [it,inserted]=halves.emplace(Half{h.width,v,g},payment);
    if(!inserted) it->second=min(it->second,payment);
}
Price& at(Table& T,int j,int d,int a,int b,int edge,int c){int e=edge;assert(e>=0&&e<=190);
    assert(d>=0&&d<L&&a>=0&&a<7&&b>=0&&b<11&&c>=0&&c<=16);
    auto ptr=T.row[j][d][a][b][e][c];assert(ptr&&ptr->ok);return *ptr;
}
Z onehalf(Table& T,const Half& h,const Half& other){
    Signature z;
    for(auto row:other.second)z.plus(row[0]);
    Z total=0;
    for(auto row:other.second){z.e+=row[1];}
    assert(z.e%2==0);z.e/=2;
    for(auto [s,d,a,b,e,c]:h.second)
       total+=at(T,4,d+z.d,a+z.a,b+z.b,e+z.e+d*z.d,c+z.c).p[s-2];
    return total;
}
void join(){
    long long cases=0;
    for(auto& [h,a0]:halves)for(auto& [g,b0]:halves){
        if(h<g)break;
        cases++;
        for(int t=0;t<countT;t++){
            auto& T=tables[t];
            if(h.first+g.first>T.w-3)continue;
            Z sum=onehalf(T,h,g)+onehalf(T,g,h)-T.flat[5]*(a0+b0);
            for(auto [i,a]:h.groups)for(auto [j,b]:g.groups)
                if(i+j>=2)sum+=T.group[3+i+j][a+b];
            T.best=max(T.best,sum);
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
        // The new event charges arity minus two to itself. For each
        // predecessor x and each man p at the new event, charge one to x
        // iff the previous use of p is absent or strictly before x.
        g.skip[m]=length-2;
        for(int z=past;z;z&=z-1){
            int j=first(z);
            for(int r=men;r;r&=r-1){
                if(!(h.past[first(r)] & ~h.events[j].past))++g.skip[j];
            }
        }
        if(size==5){
            // Each incomparable pair of predecessors of the appended rotation
            // is a source of a charge on an inactive man at its destination.
            for (int z=past;z;z&=z-1){
                int i=first(z);
                for (int w=past&h.events[i].link&(bit(i)-1);w;w&=w-1){
                    int j=first(w);
                    for (int r=men;r;r&=r-1){
                        int prior=h.past[first(r)];
                        if(!(prior & ~h.events[i].past) || !(prior & ~h.events[j].past))g.pairpay++;
                    }
                }
            }
        }
        g.used=used;g.sig.plus(size);g.sig.e+=pop((bit(m)-1)^past);assert(g.sig.d<=2*N);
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
                x.local.e+=pop(x.link&y.link&(bit(first(z))-1));y.local.e+=pop(x.link&y.link);
                x.local.plus(active(x.link,g,y));
                y.local.plus(active(y.link,g,x));
                y.link|=bit(m);
            }
            if(k && x.link)extend(g,bit(m),x.link);
            visit(g,size,sup);
        }
    }
    if(length==2 || (lastSize==5 && size==5 && sup<lastMask))return;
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
        Z sum=h.correction[t]-(k<=5?h.pairpay*T.flat[k+2]:0);
        for(int i=0;i<h.sig.d;i++){
            auto& x=h.events[i];auto s=x.local;
            auto& y=at(T,k+1,s.d,s.a,s.b,s.e,s.c);
            sum+=y.p[x.s-2] - h.skip[i]*(T.flat[k+1]+(x.s==2?y.bonus:0));
        }
        if(k==3){T.best=max(T.best,sum);assert(sum<=T.cap);}
        else{
            auto z=h.sig;
            auto& y=at(T,k,z.d,z.a,z.b,z.e,z.c);
            Z debit=(T.flat[k]+y.bonus+T.slack[k])*(N-h.used);
            assert(y.least>=T.unit+sum-(k==8?T.deduction:0)+debit);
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
int main(int argc,char **argv){
    countT=argc-1;assert(countT>=1&&countT<=1);
    n=16;
    for(int i=0;i<countT;i++)readtable(tables[i],8,argv[i+1]);
    enumerate(0,5);join();
    for(int j=n/2;j>=3;--j)enumerate(j,n-2*j);
    for(int t=0;t<countT;t++){
        auto& T=tables[t];assert(T.best==T.cap);
        
        cout<<argv[t+1]<<" verified "<<n<<" "<<T.w<<" "<<T.cap<<" "<<T.unit<<" "<<T.deduction<<endl;
    }
}

