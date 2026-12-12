/* Read the uncompressed, verified R archive. Calculate D1 directly by
   removing a vertex and labelling connected components, visiting vertices
   in decreasing degree. This uses no DFS low-link or biconnectivity test.
   The output is a pipe to check.py. No edge data are written. */
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <numeric>
#include <map>
#include <unordered_map>
#include <vector>
#include <array>
using namespace std;
struct Sets {
 vector<int> p,sz;
 Sets(int n):p(n),sz(n,1){ iota(p.begin(),p.end(),0); }
 int id(int x){while (x!=p[x]) {p[x]=p[p[x]];x=p[x];} return x; }
 void merge(int x,int y){ x=id(x); y=id(y); if(x==y)return;
  if(sz[x]<sz[y])swap(x,y);
  p[y]=x; sz[x]+=sz[y];
 }
};
int main(int argc,char**argv){
 assert(argc==2);
 ifstream in(argv[1],ios::binary);
 assert(in);in.seekg(716660015);
 const int N=6634423;
 vector<vector<int>> src(4,vector<int>(N));
 for(auto &v:src){
  int a,b;
  in.read((char*)&a,4);in.read((char*)&b,4);
  assert(__builtin_bswap32(a)==13 && __builtin_bswap32(b)==N);
  in.read((char*)v.data(),4*N);assert(in);
  for(auto&x:v)x=__builtin_bswap32(x);
 }
 assert(is_sorted(src[2].begin(),src[2].end()));
 int n_skip=0,n_graphs=0,tests=0;
 for(int start=0,end;start<N;start=end){
   int id=src[2][start];
   unordered_map<int,int> pos;
   vector<array<int,3>> edges;
   for (end=start;end<N && src[2][end]==id;end++){
     int a=src[0][end],b=src[1][end]; assert(min(a,b)>0);
     if(a>b)swap(a,b);
     pos.emplace(a,pos.size());
     pos.emplace(b,pos.size());
     edges.push_back({pos.at(a),pos.at(b),src[3][end]});
   }
   ++n_graphs;
   assert((id>=1 && id<=2078)||(id>=2319 && id<=2464)||(id>=2688 && id<=2869));
   sort(edges.begin(),edges.end());edges.erase(unique(edges.begin(),edges.end()),edges.end());
   int n=pos.size(); Sets uf(n);
   for(auto e:edges)uf.merge(e[0],e[1]);
   int root=max_element(uf.sz.begin(),uf.sz.end())-uf.sz.begin();
   int size=uf.sz[root];
   if(size<40){++n_skip;continue;}
   assert(count(uf.sz.begin(),uf.sz.end(),size)==1);
   vector<int> active;
   for(int i=0;i<n;i++)if(uf.id(i)==root)active.push_back(i);
   assert((int)active.size()==size);
   vector<vector<int>> g(n);
   vector<int> raw(n); int loops=0, parallel=0, m=0;
   int pa=-1,pb=-1;
   for(auto [a,b,w]:edges)if(uf.id(a)==root){
     raw[a]++;raw[b]++;if(a==b){loops++;continue;}
     if(a==pa && b==pb){parallel++;continue;}
     pa=a;pb=b;
     g[a].push_back(b);g[b].push_back(a);m++;
   }
   sort(active.begin(),active.end(),[&](int x,int y){return g[x].size()>g[y].size();});
   int d1=0,deg=g[active[0]].size(); vector<int> q(n),label(n,-1),cnt(n);
   for(int v:active){
     if((int)g[v].size()<=d1)break; // vertex cannot increase maximum
     tests++;
     fill(label.begin(),label.end(),-1);label[v]=-2;
     for(int w:g[v]){
       if(label[w]<0){
         int tail=1;
         q[0]=w;label[w]=w;cnt[w]=0;
         for(int h=0;h<tail;++h)for(int t:g[q[h]])if(label[t]==-1){
           q[tail++]=t;label[t]=w;
         }
       }
       d1=max(d1,++cnt[label[w]]);
     }
   }
   printf("%d %d %d %d %d %d %d",id,size,m,deg,d1,loops,parallel);
   for(int j=0;j<=1;++j){
      map<int,int> hist;for(int a:active)hist[j?raw[a]:g[a].size()]++;
      printf("|");for(auto [k,c]:hist)printf("%d %d ",k,c);
   }
   printf("\n");
 }
 assert(n_graphs==2406 && n_skip==260);
 fprintf(stderr,"Verified %d candidates, skipped %d. Explicit vertex deletion tests = %d.\n",n_graphs,n_skip,tests);
}
