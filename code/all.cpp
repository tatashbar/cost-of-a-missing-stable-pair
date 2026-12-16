// Eight-by-eight upper bound. GNU C++17. No instance file or tuning parameters.
// Each row of the output is a budget of individual partner changes.
#include <bits/stdc++.h>
using namespace std;
using Byte = unsigned char;
static_assert(CHAR_BIT == 8 && sizeof(int) >= 4);
inline int pc(int x) { return __builtin_popcount((unsigned)x); }
inline int bit(int x) { return __builtin_ctz((unsigned)x); } // x != 0

// A partition is stored by marking the first index of each consecutive group.
// The first 'front' men are the participants in the preceding layer.
struct Transition {
    Byte mask[4], num, fr, part, per[256];
};
vector<Transition> ts[256][9];

void init(int part, int front) {
    auto &out = ts[part][front];
    int group[8], ng = 0;
    for (int i=0; i<8; ++i) {
        if ((part>>i)&1) ++ng;
        group[i] = ng;
    }
    Transition tr{};
    function<void(int,int,int)> enumerate = [&](int used, int d, int lower) {
        if (d) {
            // List new event blocks, then residual nonempty old groups.
            int pos=0, starts=0, image[8];
            auto add = [&](int s) {
                if (s) starts |= 1<<pos;
                for (; s; s&=s-1) image[bit(s)] = 1<<pos++;
            };
            for (int j=0; j<d; ++j) add(tr.mask[j]);
            tr.fr = pos;
            for (int i=0; i<8;) {
                int s=0, g=group[i];
                while (i<8 && group[i]==g) s |= 1<<i++;
                add(s & ~used);
            }
            tr.part=starts;
            tr.num=d;
            for (int j=1; j<256; ++j) tr.per[j]=tr.per[j&(j-1)]|image[bit(j)];
            out.push_back(tr);
        }
        for (int s=1; s<256; ++s) {
            if ((s&used) || !(s&((1<<front)-1)) || pc(s)<2) continue;
            // Take the first available members of each group. Sort events
            // by a fixed integer function of their group histograms.
            int rank=0;
            bool first=true;
            for (int i=0; i<8; ++i) if ((s>>i)&1) {
                if (i && group[i]==group[i-1] && !(((s|used)>>(i-1))&1))
                    first=false;
                rank += 1 << (3*(group[i]-1));
            }
            if (first && rank>=lower) {
                tr.mask[d]=s;
                enumerate(used|s,d+1,rank);
            }
        }
    };
    enumerate(0,0,0);
}

// Packed string: group starts, front, then triples (mask, count, max cost)
// sorted by unsigned mask, for nonzero counts and support size at most six.
// The table index retains the header and only triples of size at most four.
struct Rep { int total; string data; };
using Table = unordered_map<string,vector<Rep>>;
Table layer[57];

int loss(const string &x, const string &y) {
    int sum=0;
    for (size_t j=2,i=2; j<x.size(); j+=3) {
        int m=Byte(x[j]), p=pc(m);
        if (p<=4) continue;
        while (i<y.size() && Byte(y[i])<m) i+=3;
        int diff=Byte(x[j+1]);
        if (i<y.size() && y[i]==x[j]) diff-=Byte(y[i+1]);
        if (diff>0) sum+=diff*(7-p);
    }
    return sum;
}

void insert_state(int t, string &x, int value) {
    string key=x.substr(0,2);
    for (size_t j=2; j<x.size(); j+=3)
        if (pc(Byte(x[j]))<=4) key.append(x,j,3);
    auto &list=layer[t][move(key)];
    // The record with the larger total must cover every possible deficit.
    for (int i=int(list.size())-1; i>=0; --i) {
        int delta=list[i].total-value;
        if (delta>=0 && delta>=loss(x,list[i].data)) return;
        if (delta<=0 && -delta>=loss(list[i].data,x)) {
            swap(list[i],list.back());
            list.pop_back();
        }
    }
    list.push_back({value,move(x)});
}

long long attempts;
void expand(int t, const Rep &old) {
    const string &x=old.data;
    int part=Byte(x[0]), front=Byte(x[1]);
    if (ts[part][front].empty()) init(part,front);
    int count[256]={}, cost[256]={}, ids[256];
    for (const Transition &tr: ts[part][front]) {
        if (t+tr.fr>56) continue;
        ++attempts;
        int total=old.total, n=0;
        bool good=true;
        for (size_t j=2; good && j<x.size(); j+=3) {
            int m=Byte(x[j]), a=Byte(x[j+1]), c=Byte(x[j+2]);
            int internal=0, required=m, option[4], k=0;
            for (int h=0; h<tr.num; ++h) {
                int s=tr.mask[h];
                if ((s&m)==s) internal+=pc(s);
                if (s&m) required|=s;
                else option[k++]=s;
            }
            // Place the contained events first. Three swaps on three men
            // cannot be consecutive. Two consecutive triples are allowed.
            int p=pc(m);
            if ((p<=4 && c+internal>p*(p-1)) ||
                (p==3 && c==4 && internal==2)) { good=false; break; }
            total+=a*((1<<k)-1);
            if (pc(required)>6) continue;
            for (int r=0; r<(1<<k); ++r) {
                int u=required;
                for (int h=0; h<k; ++h) if ((r>>h)&1) u|=option[h];
                int size=pc(u);
                if (size>6) continue;
                int w=tr.per[u];
                int next=c+pc(w&((1<<tr.fr)-1));
                if (size<=4 && next>size*(size-1)) { good=false; break; }
                if (!count[w]) ids[n++]=w;
                count[w]+=a;
                cost[w]=max(cost[w],next);
            }
        }
        if (good) {
            sort(ids,ids+n);
            string data(2+3*n,0);
            data[0]=tr.part;
            data[1]=tr.fr;
            for (int j=0; j<n; ++j) {
                int w=ids[j];
                if (count[w]>255 || cost[w]>56) throw overflow_error("packed record");
                data[2+3*j]=w;
                data[3+3*j]=count[w];
                data[4+3*j]=cost[w];
            }
            insert_state(t+tr.fr,data,total);
        }
        for (int j=0; j<n; ++j) count[ids[j]]=cost[ids[j]]=0;
    }
}

int main() {
    string root("\1\10\0\1\0",5); // one group, all eight eligible, empty filter
    insert_state(0,root,1);
    cout<<"cost keys records attempts best\n";
    int best=0;
    for (int t=0; t<=56; ++t) {
        int mx=0;
        long long records=0;
        attempts=0;
        for (const auto &item:layer[t]) for (const Rep &r:item.second) {
            ++records;
            mx=max(mx,r.total);
            expand(t,r);
        }
        best=max(best,mx);
        cout<<t<<" "<<layer[t].size()<<" "<<records<<" "<<attempts<<" "<<mx<<endl;
        Table().swap(layer[t]);
    }
    cout<<"maximum "<<best<<endl;
    return best==268 ? 0 : 1;
}
