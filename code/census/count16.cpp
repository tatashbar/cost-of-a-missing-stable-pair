// Counts the stable matchings and the stable pairs of complete strict profiles with at most sixteen couples.
// Input (standard input): blocks consisting of n, then the n men's lists and the n women's lists (0-based, best
// first). The search assigns men one at a time, always a man with the fewest remaining women; assigning woman w to
// man m removes w from the other domains and every woman w2 that would form a blocking pair with the couples
// (m, w) and (m2, w2). Every blocking pair of a perfect matching is tested when the later of its two couples is added.
// Output per profile: n, the number of stable matchings, the number of stable pairs and the pairs in no stable matching.
#include <cstdio>
#include <cstring>

static int n, mr[16][16], wr[16][16];
static unsigned short forb[16][16][16];
static long long cnt; static unsigned pairs[16]; static int asg[16];
static void rec(unsigned short dom[16], int left){
  if(!left){ cnt++; for(int i=0;i<n;i++) pairs[i]|=1u<<asg[i]; return; }
  int best=-1,bs=99; for(int m=0;m<n;m++) if(asg[m]<0){ int s=__builtin_popcount(dom[m]); if(s<bs){bs=s;best=m;} }
  if(bs==0) return;
  int m=best; unsigned short d=dom[m];
  while(d){ int w; w=__builtin_ctz(d); d&=d-1;
    unsigned short nd[16]; bool dead=false;
    for(int m2=0;m2<n;m2++){ if(asg[m2]>=0||m2==m){ nd[m2]=dom[m2]; continue; }
      nd[m2]=dom[m2]&~(1u<<w)&~forb[m][w][m2]; if(!nd[m2]) {dead=true;break;} }
    if(dead) continue;
    asg[m]=w; rec(nd,left-1); asg[m]=-1; }
}
int main(){
  while(scanf("%d",&n)==1){
    int ml[16][16],wl[16][16];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){scanf("%d",&ml[i][j]); mr[i][ml[i][j]]=j;}
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){scanf("%d",&wl[i][j]); wr[i][wl[i][j]]=j;}
    for(int i=0;i<n;i++){ int a=0,b=0; for(int j=0;j<n;j++){a|=1<<ml[i][j]; b|=1<<wl[i][j];} if(a!=(1<<n)-1||b!=(1<<n)-1){printf("bad list\n");return 1;} }
    for(int m=0;m<n;m++)for(int w=0;w<n;w++)for(int m2=0;m2<n;m2++){ unsigned short f=0;
      for(int w2=0;w2<n;w2++){ if(w2==w) continue;
        if(mr[m][w2]<mr[m][w] && wr[w2][m]<wr[w2][m2]) f|=1<<w2;
        if(mr[m2][w]<mr[m2][w2] && wr[w][m2]<wr[w][m]) f|=1<<w2; }
      forb[m][w][m2]=f; }
    unsigned short dom[16]; for(int i=0;i<n;i++){dom[i]=(unsigned short)((1u<<n)-1); asg[i]=-1; pairs[i]=0;}
    cnt=0; rec(dom,n);
    int sp=0; for(int i=0;i<n;i++) sp+=__builtin_popcount(pairs[i]);
    printf("n %d stable %lld stable_pairs %d",n,cnt,sp); if(sp<n*n) for(int i=0;i<n;i++) for(int w=0;w<n;w++) if(!(pairs[i]>>w&1)) printf(" miss(%d,%d)",i,w); printf("\n"); fflush(stdout);
  }
}
