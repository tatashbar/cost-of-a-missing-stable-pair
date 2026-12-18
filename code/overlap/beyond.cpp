// Enumerate directed partner transfers and all routings through the
// 316 residual records. Run ./beyond <forced.txt with assertions on.
#include <bits/stdc++.h>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
using W=array<unsigned char,8>;
vector<vector<int>> m;
long long visits;
bool search(int j,W p,W s){
 ++visits;
 if(j==(int)m.size())return true;
 const auto& a=m[j];
 int l=a.size();
 if(l==2){
 int i=a[0],k=a[1];
 if((s[i]&p[k])||(s[k]&p[i]))return false;
 s[i]|=p[k];s[k]|=p[i];swap(p[i],p[k]);
 if(search(j+1,p,s))return true;
 swap(s[i],s[k]);swap(p[i],p[k]);
 return search(j+1,p,s);
 }
 assert(l==3);
 for(int d=1;d<l;d++){
  W q=p,t=s;
  bool ok=true;
  for(int r=0;r<l;r++){
    int x=a[r],y=a[(r+d)%l];
    q[x]=p[y];
    if(s[x]&p[y])ok=false;
    t[x]|=p[y];
  }
  if(!ok)continue;
  auto b=a;
  do{
    W u=q,v=t;
    for(int r=0;r<l;r++){u[a[r]]=q[b[r]];v[a[r]]=t[b[r]];}
    if(search(j+1,u,v)) return true;
  }while(next_permutation(b.begin(),b.end()));
 }
 return false;
}
int main(){
 string line;
 map<pair<int,int>,int> counts,valid;
 while(getline(cin,line)){
  int c,n,b;
  istringstream f(line);
  f>>c>>n;
  m.clear();
  while(f>>b){vector<int> a;for(int i=0;i<8;i++)if(b>>i&1)a.push_back(i);m.push_back(a);}
  ++counts[{c,n}];
  W p;for(int i=0;i<8;i++)p[i]=1<<i;
  if(search(0,p,p)){valid[{c,n}]++;cerr<<line<<"\n";}
 }
 for(auto &[q,b]:counts)cout<<q.first<<" "<<q.second<<" "<<b<<" "<<valid[q]<<endl;
 cout<<"visits "<<visits<<endl;
 assert((counts==map<pair<int,int>,int>{{{54,240},120},{{54,241},12},{{54,242},96},{{55,240},48},{{55,241},8},{{55,242},32}}));
 assert((valid==map<pair<int,int>,int>{{{54,240},24},{{54,241},0},{{54,242},0},{{55,240},0},{{55,241},0},{{55,242},0}}));
 assert(visits==34258852);

}
