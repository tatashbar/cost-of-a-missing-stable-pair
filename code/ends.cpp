// Degree-two envelope for 16 strands. Standard C++17 with GNU bit counts.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <vector>
using namespace std;
static_assert(sizeof(int)>=4);
using Byte=uint8_t;
using Bits=array<Byte,256>;   // subset map
using Row=array<int,8>;      // column masks
using Values=array<int,256>;
using Key=array<Byte,10>;     // retain both complementary four-sets
using Table=map<Key,Values>;
inline int card(int x){return __builtin_popcount((unsigned)x);}
int indexOf(int x){return __builtin_ctz((unsigned)x);}
struct Shape {
    vector<int> sets;
    Row edges{};
    int e[256]{}, idx[256]{};
    vector<Bits> internal, exchanges;
    Bits orbit{};
};
const int NS=7;
Shape h[NS];
vector<int> cycles[NS]={{2,2,2,2},{2,2,4},{2,3,3},{2,6},{3,5},{4,4},{8}};
Bits image(const Row &r){
    Bits a{};
    for(int i=1;i<256;++i)a[i]=a[i&(i-1)]|r[indexOf(i)];
    return a;
}
Row identityRow(){Row p;for(int i=0;i<8;++i)p[i]=1<<i;return p;}
int internalCount(const Row&r,int S) {
    int ans=0;
    for(int x:r)if(x&&!(x&~S))++ans;
    return ans;
}
void prepare(int z){
    Shape &a=h[z];
    vector<int> blocks;
    int n=0;
    for(int d:cycles[z]){
        blocks.push_back(((1<<d)-1)<<n);
        for(int j=0;j<d;++j)a.edges[n+j]=(1<<(n+j))|(1<<(n+(j+1)%d));
        n+=d;
    }
    a.orbit=image(identityRow());
    fill(begin(a.idx),end(a.idx),-1);
    for(int s=0;s<256;++s) {
        a.e[s]=internalCount(a.edges,s);
        if(s==0||card(s)>4||a.e[s]!=card(s))continue;

        a.idx[s]=(int)a.sets.size();

        a.sets.push_back(s);
    }
    assert(a.sets.size()<=10);
    Row p=identityRow(), sorted=a.edges;
    sort(sorted.begin(),sorted.end());
    do{
        Bits f=image(p);
        Row r;
        for(int i=0;i<8;++i)r[i]=f[a.edges[i]];
        sort(r.begin(),r.end());
        if(r!=sorted)continue;
        bool fixed=true, straight=true;
        for(int b:blocks){
            if(b!=f[b])fixed=false;
            for(int j=1;j<card(b);j++)
                if(p[indexOf(b)+j]!=(p[indexOf(b)]<<j))straight=false;
        }
        if(fixed){
            a.internal.push_back(f);
            for(int i=0;i<256;++i)a.orbit[i]=min(a.orbit[i],f[i]);
        }
        if(straight)a.exchanges.push_back(f);
    }while(next_permutation(p.begin(),p.end()));
}
struct Op{
    Bits pred{};  // union of predecessor pairs of chosen new vertices
    int dest, width;
    Key v{},prior{},seed{};
};
vector<Op> middle[NS],terminal[NS];
Op operation(const Row&r,int z,int target,int width){
    Op op;op.pred=image(r);op.dest=target;op.width=width;
    for(unsigned i=0;i<h[z].sets.size();++i){
        int s=h[z].sets[i];
        op.v[i]=internalCount(r,s);

    }
    if(target>=0)for(unsigned i=0;i<h[target].sets.size();++i){
        int s=op.pred[h[target].sets[i]];
        assert(card(s)==card(h[target].sets[i]));
        int old=h[z].idx[s];
        op.prior[i]=old+1;
        op.seed[i]=16+h[z].e[s]; // (run length 2, internal pairs e)
    }
    return op;
}
bool legal(const Key &k, const Op &op, int z){
    for(unsigned i=0;i<h[z].sets.size();++i){
        int r=card(h[z].sets[i]), L=k[i]/8,u=k[i]%8;
        if(r*L+u+op.v[i]>r*(2*r-1))return false;
    }
    return true;
}
Key advanceKey(const Key &key,const Op &op){
    Key out{};
    for(unsigned j=0;j<h[op.dest].sets.size();++j){
        int p=op.prior[j];
        out[j]=(p?key[p-1]+8:op.seed[j]);
    }
    return out;
}
map<Row,pair<int,Row>> full;
void makeFull(){
    for(int z=0;z<NS;++z){
        Row p=identityRow();
        do{
            Row r;
            for(int i=0;i<8;i++){
                int x=h[z].edges[i];r[i]=p[indexOf(x)]|p[indexOf(x&(x-1))];
            }
            Row key=r;sort(key.begin(),key.end());
            full.emplace(key,make_pair(z,r));
        }while(next_permutation(p.begin(),p.end()));
    }
    assert(full.size()==6202);
}
// Insertion sort of a prefix of a length-eight row.
void sortPrefix(Row &r, int k) {
    assert(0<=k && k<=8);
    for(int i=1;i<k;++i){
        int j=i;
        while(j>0 && r[j]<r[j-1]){
            swap(r[j],r[j-1]); --j;
        }
    }
}
set<Row> ends;
void makeEnds(Row r,int k,int occupied,int twice,int last){
    ends.insert(r);
    if(k==7)return;
    for(int s=last;s<256;s++){
        if(card(s)!=2||(s&twice))continue;
        r[k]=s;
        makeEnds(r,k+1,occupied|s,twice|(s&occupied),s);
    }
}
void listOps(int z){
    set<Row> seen;
    for(auto &it:full){
        #ifndef NO_MAP_REDUCTION
        if(seen.count(it.first))continue;
        #endif
        int dst=it.second.first;
        middle[z].push_back(operation(it.second.second,z,dst,8));
        for(auto &f:h[z].internal){
            Row r;
            for(int j=0;j<8;j++)r[j]=f[it.first[j]];
            sort(r.begin(),r.end());seen.insert(r);
        }
    }
    seen.clear();
    for(const auto &it:ends){
        #ifndef NO_MAP_REDUCTION
        if(seen.count(it))continue;
        #endif
        int k=0;while(k<8&&it[k])++k;
        assert(k<=7);
        terminal[z].push_back(operation(it,z,-1,k));
        for(const auto &f:h[z].internal){
            Row r{};for(int j=0;j<k;j++)r[j]=f[it[j]];
            sortPrefix(r,k);seen.insert(r);
        }
    }
}


void relax(Values&out,const Values&v,const Op&op){
    Values b;
    for(int j=0;j<256;j++)b[j]=v[op.pred[j]];
    for(int i=1;i<256;i*=2)for(int p=0;p<256;p+=2*i)
        for(int j=p;j<p+i;j++) b[j]+=b[j+i];
    for(int j=0;j<256;j++)out[j]=max(out[j],b[j]);
}
Table cur[NS],nxt[NS];
int symmetrise(int z){
    Shape &a=h[z];
    cur[z].clear();
    for(const auto &kv:nxt[z]){
        Key best;best.fill(255);
        vector<const Bits*> pm;
        for(const auto&f:a.exchanges){
            Key k{};
            for(unsigned j=0;j<a.sets.size();j++){int x=f[a.sets[j]]; assert(a.idx[x]>=0); k[a.idx[x]]=kv.first[j];}
            if(k<best){best=k;pm.clear();}
            if(k==best)pm.push_back(&f);
        }
        Values &v=cur[z][best];
        for(const Bits *ptr:pm)for(int j=0;j<256;j++){
            int t=a.orbit[(*ptr)[j]]; v[t]=max(v[t],kv.second[j]);
        }
    }
    nxt[z].clear();int best=0;
    for(auto&kv:cur[z]){
        Values&v=kv.second;
        for(int j=0;j<256;j++){v[j]=v[a.orbit[j]];assert(v[j]<=1000000);}
        best=max(best,v[0]);
    }
    return best;
}
void partialHeads(int a){
    set<Row> seen;
    int count=0;
    for(const auto&r:ends){
        if(seen.count(r))continue;
        int k=0;while(k<8&&r[k])++k;
        if(a>=0 && a!=k)continue;
        Row p=identityRow();
        do{
            Row y{};
            for(int j=0;j<k;++j){int s=r[j];y[j]=p[indexOf(s)]|p[indexOf(s&(s-1))];}
            sortPrefix(y,k);
            seen.insert(y);
        }while(next_permutation(p.begin(),p.end()));
        ++count;
        Values v{}; Bits intern{};
        for(int s=0;s<256;s++)intern[s]=internalCount(r,s);
        for(int s=0;s<256;s++){
            for(int b=s;;b=(b+1)|s){
                v[s]+=1<<intern[b^255];
                if(b==255)break;
            }
        }
        for(const auto &it:full){
            int z=it.second.first;
            const auto&cols=it.second.second;
            Key key{};
            for(unsigned j=0;j<h[z].sets.size();++j){
                int mask=h[z].sets[j], source=0;
                for(int i=0;i<8;i++)if(mask>>i&1)source|=cols[i];
                int u=intern[source];
    
                key[j]=16+u;
            }
            relax(nxt[z][key],v,operation(cols,z,z,8));
        }
    }
    printf("partial first-layer shape classes %d\n",count);
}
// Mode 0 has no special left end. Mode -1 maximizes over all sizes 0..7.
// Modes 1..4 keep that exact number of pairs at the left end.
// A final non-full layer is evaluated directly as a sum over its subsets.
void run(int mode,int maxT){
    if(mode)partialHeads(mode);
    printf("left=%d\n",mode);
    puts("full states moves upper-empty  upper-final[0..7]");
    for(int t=2;t<=maxT;++t){
        int best=0,states=0,tries=0;
        Values last{};
        for(int z=0;z<NS;z++){
            best=max(best,symmetrise(z));
            states+=cur[z].size();
        }
        bool addLast=(mode==-1 || t==14);
        for(int z=0;z<NS;z++)for(const auto &kv:cur[z]){
            const auto &k=kv.first;const auto &v=kv.second;
            if(t<maxT)for(const auto&op:middle[z])if(legal(k,op,z)){
                ++tries;relax(nxt[op.dest][advanceKey(k,op)],v,op);
            }
            if(addLast)for(const auto &op:terminal[z])if(legal(k,op,z)){
                int s=0;for(int i=0;i<(1<<op.width);i++)s+=v[op.pred[i]];
                last[op.width]=max(last[op.width],s);
            }
        }
        printf("%2d %5d %7d %7d ",t,states,tries,best);
        if(addLast){
            for(int i=0;i<=7;i++){
                printf(" %d",last[i]);
                if(mode<=0 || mode+i<=7)assert(last[i]<=190112);
                if(mode>0 && mode+i<=8)assert(last[i]<=195472);
            }
        }
        if(mode==0&&t==14)assert(last[7]==190112);
        if(mode==0&&t==15)assert(best==195472);
        puts("");fflush(stdout);
    }
}
int main(){
    for(int z=0;z<NS;z++)prepare(z);
    makeFull();makeEnds({},0,0,0,0);
    printf("maps %zu, incomplete endings %zu\n",full.size(),ends.size());fflush(stdout);
    Values initial;
    for(int s=0;s<256;s++)initial[s]=1<<(8-card(s));
    for(int z=0;z<NS;z++){
        listOps(z);
        printf("shape %d, moves %zu, endings %zu\n",z,middle[z].size(),terminal[z].size());fflush(stdout);
        Key key{};
        for(unsigned j=0;j<h[z].sets.size();++j)key[j]=16;
        relax(nxt[z][key],initial,operation(h[z].edges,z,z,8));
    }
    run(0,15);
    run(-1,13);
    for(int i=1;i<=4;i++)run(i,14);
}
