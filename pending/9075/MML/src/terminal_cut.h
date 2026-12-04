#ifndef MML_TERMINAL_CUT_H
#define MML_TERMINAL_CUT_H
// Called at a singleton start of a native contracted level. Prices in range
// are already divided by GLOBAL total degree. All arithmetic is exact.
namespace terminal_cut {
inline std::atomic<unsigned long long> attempt{0}, accepted{0}, merged{0}, nanos{0}, checked{0};
inline bool enabled(){ const char* p=std::getenv("MML_TERMINAL_CUT"); return p && std::string(p)=="1"; }
struct Clock {std::chrono::steady_clock::time_point t=std::chrono::steady_clock::now();
 ~Clock(){nanos.fetch_add(std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-t).count(),std::memory_order_relaxed);} };
struct DS {Labels p; explicit DS(int n):p(n){std::iota(p.begin(),p.end(),0);}
 int root(int a){while(p[a]!=a){p[a]=p[p[a]];a=p[a];}return a;}
 bool join(int a,int b){a=root(a);b=root(b);if(a==b)return false;p[b]=a;return true;}};
// Signed capacities at the upper end. For larger blocks route all negative
// pair demands over a positive spanning tree. A positive slack on every tree
// edge implies strict positivity across every nontrivial cut.
inline bool allcuts(const Labels& b,const std::vector<Integer>& s,int n){
 int z=b.size();if(z==1)return true;
 auto w=[&](int i,int j)->const Integer&{return s[b[i]*n+b[j]];};
 if(z<=8){
  for(unsigned m=1;m<(1u<<(z-1));++m){Integer v=0;
   for(int i=0;i<z;++i)if(m&(1u<<i))
    for(int j=0;j<z;++j)if(!(m&(1u<<j)))v+=w(i,j);
   if(v<=0)return false;
  }return true;
 }
 std::vector<std::pair<int,int>> pos;for(int i=0;i<z;++i)for(int j=i+1;j<z;++j)if(w(i,j)>0)pos.emplace_back(i,j);
 std::sort(pos.begin(),pos.end(),[&](auto a,auto b){return w(a.first,a.second)>w(b.first,b.second);});
 DS tree(z);std::vector<Labels> adj(z);
 for(auto [i,j]:pos)if(tree.join(i,j)){adj[i].push_back(j);adj[j].push_back(i);}
 Labels parent(z,-1),depth(z),q{0};parent[0]=0;std::vector<Integer> slack(z);
 for(unsigned k=0;k<q.size();++k)for(int v:adj[q[k]])if(parent[v]<0){
  parent[v]=q[k];depth[v]=depth[q[k]]+1;slack[v]=w(v,q[k]);q.push_back(v);}
 if((int)q.size()!=z)return false;
 for(int i=0;i<z;++i)for(int j=i+1;j<z;++j)if(w(i,j)<0){
  int a=i,c=j;while(a!=c){if(depth[a]<depth[c])std::swap(a,c);
   slack[a]+=w(i,j);if(slack[a]<=0)return false;a=parent[a];}
 }return true;
}
template<class W> bool certify(const BranchLevel<W>& level,const BranchRange& r,Labels& projected){
 const int n=level.degree.size();if(!r.hi||n>48||n<2)return false;
 Clock timer; ++attempt;
 const auto& l=*r.lo;const auto& h=*r.hi;DS d(n);
 std::vector<Integer> s(n*n);std::vector<W> row(n);
 for(int i=0;i<n;++i){
  std::fill(row.begin(),row.end(),W(0));level.raw_edges(i,0,[&](int j,const W& w){if(j>i)row[j]+=w;});
  for(int j=i+1;j<n;++j){Integer p=Integer(level.degree[i])*level.degree[j];
   if(Integer(row[j])*l.den>p*l.num)d.join(i,j);
   s[j*n+i]=s[i*n+j]=Integer(row[j])*h.den-p*h.num;
  }
 }
 std::vector<Labels> blocks(n);Labels rep(n);for(int i=0;i<n;++i){rep[i]=d.root(i);blocks[rep[i]].push_back(i);}
 for(auto& b:blocks)if(!b.empty()&&!allcuts(b,s,n))return false;
 const auto nb=std::count_if(blocks.begin(),blocks.end(),[](auto& b){return !b.empty();});
 tiny_project(projected,rep);++accepted;merged+=n-nb;checked+=n;return true;
}
}
#endif
