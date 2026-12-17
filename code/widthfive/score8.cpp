// Compile with g++ -O3 -std=c++17 score8.cpp -o score8
#include <algorithm>
#include <cstdio>
#include <cstdlib>
using namespace std;

template<int g, int q, int bound>
struct Search {
    int reach[g], seen[g], mate[g], stage[60], mask[60], word[60][10];
    int ids[g]={}, prior[32]={},ht[g]={};
    long long visits = 0;
    static int pc(int x) { return __builtin_popcount(x); }

    // Generate a directed cycle of the chosen length with least member src.
    void generate(int x, int i, int score, int budget,
                  int k, int len, int active, int src, int M, int R) {
        int *a = word[i], u = a[k-1];
        if (k < len) {
            for (int v = src+1; v <= min(g-1,active); ++v) {
                if ((M >> v & 1) || (seen[v] >> mate[u] & 1)) continue;
                if (pc(R | reach[v]) > x) continue;
                a[k] = v;
                generate(x, i, score, budget, k+1, len, max(active,v+1),
                         src, M | (1<<v), R | reach[v]);
            }
            return;
        }
        if ((seen[src] >> mate[u] & 1) || pc(R) != x) return;
        // Use the lexicographically first sequence of least labels at this stage.
        for(int z=i-1; z>=0 && stage[z]==x && !(mask[z]&M); --z)
            if (__builtin_ctz(mask[z])>src) return;
        stage[i]=x;
        mask[i]=M;
        int ho[g],h=0;for(int j=0;j<len;j++)h=max(h,ht[a[j]]); h++;
        int oi[g]; prior[i]=0;for(int j=0;j<len;j++)prior[i]|=ids[a[j]];
        int old[g], v=mate[a[len-1]];
        for (int j=len-1; j>=0; --j) {
            int w=a[j];
            old[j]=reach[w];oi[j]=ids[w];ids[w]=prior[i]|(1<<i); ho[j]=ht[w]; ht[w]=h;
            reach[w]=R;
            mate[w]=j ? mate[a[j-1]] : v;
            seen[w] |= 1<<mate[w];
        }
        visit(active, x, i+1, score+(h>=3?q-x:0), budget+len);

        v=mate[a[0]];
        for (int j=0; j<len; ++j) {
            int w=a[j];
            reach[w]=old[j];ids[w]=oi[j]; ht[w]=ho[j];
            seen[w] ^= 1<<mate[w];
            mate[w]= j+1==len ? v : mate[a[j+1]];
        }
    }

    void visit(int used, int x, int i, int score, int budget) {
        ++visits;

        if (score > bound) {
            // Positions 0..19 indicate a chain top. Bit 30 records length >= 2.
            int total = 0;
            for (int j=0; j<i; ++j) total += q-stage[j];
            int top[3] = {};
            auto color = [&](auto self, int j, int upper) -> bool {
                if (upper <= bound) return false;
                if (j == i) return true;
                for (int &c : top) {
                    if (c && !(c & prior[j])) continue;
                    int was = c;
                    int loss = (c >> 30) ? 0 : q-stage[j];
                    c = (1 << j) | (c ? (1 << 30) : 0);
                    if (self(self, j+1, upper-loss)) return true;
                    c = was;
                }
                return false;
            };
            if (color(color, 0, total)) {
                fprintf(stderr, "Gap score above %d found.\n", bound);
                abort();
            }
        }
        if (x >= q) return;
        int ub=score;
        for (int j=x; j<q; ++j) ub += (g*(j-1)-budget)/2;
        if (ub <= bound) return;
        // A possible future partner must be at a label with compatible support.
        if(i>3) {
            int room[q] = {};
            for (int v=0;v<g;v++) {
                int avail[q] = {}, met=pc(seen[v]);
                for(int j=0;j<g;j++){
                    if ((seen[v] >> mate[j]) & 1) continue;
                    int p=max(x,pc(reach[v]|reach[j]));
                    if(p<q)avail[p]++;
                }
                int t=0;
                for(int p=x;p<q;p++){
                    t+=avail[p];room[p]+=min(t,p-met);
                }
            }
            ub=score;
            for (int p=x;p<q;p++)ub+=room[p]/2;
            if(ub<=bound)return;
        }
        for (int len=2; len<=x; ++len) {
            int next=score+q-x;
            for (int j=x; j<q; ++j) next += max(0,g*(j-1)-budget-len)/2;
            if (next<=bound) break;
            for (int a=0; a<=min(used,g-len); ++a) {
                word[i][0]=a;
                generate(x,i,score,budget,1,len,max(used,a+1),a,1<<a,reach[a]);
            }
        }

        visit(used,x+1,i,score,budget);
    }

    void run() {
        for (int j=0;j<g;++j) {
            seen[j]=reach[j]=1<<j;
            mate[j]=j;
        }
        visit(0,2,0,0,0);
        printf("g=%d upper=%d visits=%lld\n",g,bound,visits);
    }
};

int main(){Search<8,7,18>().run();}
