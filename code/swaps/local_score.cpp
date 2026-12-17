// Compile with g++ -O3 -std=c++17 local_score.cpp -o local_score
#include <algorithm>
#include <cstdio>
#include <cstdlib>
using namespace std;

template<int g, int bound>
struct Search {
    int reach[g], seen[g], mate[g], stage[32], mask[32], word[32][5];
    long long visits = 0;
    static int pc(int x) { return __builtin_popcount(x); }

    // Generate a directed cycle of the chosen length with least member src.
    void generate(int used, int x, int i, int score, int budget,
                  int k, int len, int active, int src, int M, int R) {
        int *a = word[i], u = a[k-1];
        if (k < len) {
            for (int v = src+1; v <= min(g-1,active); ++v) {
                if ((M >> v & 1) || (seen[v] >> mate[u] & 1)) continue;
                if (pc(R | reach[v]) > x) continue;
                a[k] = v;
                generate(used, x, i, score, budget, k+1, len, max(active,v+1),
                         src, M | (1<<v), R | reach[v]);
            }
            return;
        }
        if ((seen[src] >> mate[u] & 1) || pc(R) != x) return;
        // Commute only when the later event introduces no labels.
        if (active == used) {
            for (int z=i-1; z>=0 && stage[z]==x && !(mask[z]&M); --z)
                if (mask[z]>M) return;
        }
        stage[i]=x;
        mask[i]=M;
        int old[g], v=mate[a[len-1]];
        for (int j=len-1; j>=0; --j) {
            int w=a[j];
            old[j]=reach[w];
            reach[w]=R;
            mate[w]=j ? mate[a[j-1]] : v;
            seen[w] |= 1<<mate[w];
        }
        visit(active, x, i+1, score+6-x, budget+len);
        v=mate[a[0]];
        for (int j=0; j<len; ++j) {
            int w=a[j];
            reach[w]=old[j];
            seen[w] ^= 1<<mate[w];
            mate[w]= j+1==len ? v : mate[a[j+1]];
        }
    }

    void visit(int used, int x, int i, int score, int budget) {
        ++visits;
        if (score > bound) abort();
        if (x > 5) return;
        int ub=score;
        for (int j=x; j<=5; ++j) ub += (g*(j-1)-budget)/2;
        if (ub <= bound) return;
        for (int len=2; len<=x; ++len) {
            int next=score+6-x;
            for (int j=x; j<=5; ++j) next += max(0,g*(j-1)-budget-len)/2;
            if (next<=bound) break;
            for (int a=0; a<=min(used,g-len); ++a) {
                word[i][0]=a;
                generate(used,x,i,score,budget,1,len,max(used,a+1),a,1<<a,reach[a]);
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

int main() {
    Search<10,36>().run();
}
