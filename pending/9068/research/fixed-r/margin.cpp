#include <boost/multiprecision/cpp_int.hpp>
#include <vector>
#include <fstream>
#include <iostream>
#include <numeric>
#include <cassert>
#include <algorithm>
#include <chrono>
#include <stdexcept>
using U=unsigned __int128;using S=boost::multiprecision::int256_t;using I=int32_t;using std::vector;
using C=std::chrono::steady_clock;
template<class X>X val(std::ifstream& f){X x;f.read((char*)&x,sizeof x);if(!f)throw 1;return x;}
template<class X>vector<X> arr(std::ifstream&f,int n){vector<X>a(n);f.read((char*)a.data(),n*sizeof(X));if(!f)throw 1;return a;}
std::string supplied_total;
struct Graph{I n,m;S T;vector<int>head,other;vector<U>w,deg;vector<uint8_t>cc;
 Graph(const char*file):T(supplied_total){std::ifstream g(file,std::ios::binary);n=val<I>(g);m=val<I>(g);int nt=val<I>(g);
 if(n<1||n>1000000||m<0||m>100000000||nt<1||nt>256||T<=0||T>=(S(1)<<92))throw std::runtime_error("unsupported graph dimensions or global total");w=arr<U>(g,nt);auto u=arr<I>(g,m),v=arr<I>(g,m);auto c=arr<uint8_t>(g,m);head.resize(n+1);deg.resize(n);
  for(auto value:w)if(value==0||S(value)>T)throw std::runtime_error("unsupported weight");
  for(int e=0;e<m;++e){if(u[e]<0||u[e]>=n||v[e]<0||v[e]>=n||v[e]==u[e]||c[e]>=nt)throw std::runtime_error("invalid undirected edge");++head[u[e]+1];++head[v[e]+1];deg[u[e]]+=w[c[e]];deg[v[e]]+=w[c[e]];}
  S local=0;for(auto di:deg)local+=S(di);if(local>T)throw std::runtime_error("local degree exceeds supplied global total");
  std::partial_sum(head.begin(),head.end(),head.begin());auto z=head;other.resize(2*m);cc.resize(2*m);
  for(int e=0;e<m;++e){int a=z[u[e]]++,b=z[v[e]]++;other[a]=v[e];cc[a]=c[e];other[b]=u[e];cc[b]=c[e];}}};

using V=__int128;
struct RCert{S gap,wscore;U links;int src,win;bool has,valid;};
#ifndef NEAR_COUNT
#define NEAR_COUNT 4
#endif
constexpr int FRONT=NEAR_COUNT;
struct Near{std::array<S,FRONT+1> gap;std::array<int,FRONT+1> who;int n=0;};
struct Bloom{std::array<uint64_t,8> bits{};
 static uint32_t mix(uint32_t a){a^=a>>16;a*=0x7feb352dU;a^=a>>15;a*=0x846ca68bU;return a^(a>>16);}
 void add(int c){auto h=mix(uint32_t(c));unsigned u=h&511,v=(h>>16)&511;bits[u>>6]|=1ULL<<(u&63);bits[v>>6]|=1ULL<<(v&63);}
 bool may(int c)const{auto h=mix(uint32_t(c));unsigned u=h&511,v=(h>>16)&511;return ((bits[u>>6]>>(u&63))&1)&&((bits[v>>6]>>(v&63))&1);}
};
bool bloom_on=false;std::vector<Bloom> bf;bool sparse_on=false;bool near_on=false;std::vector<Near> near_info;
bool margin_on=false;bool record_rows=false;std::vector<RCert> rc;
struct Step{int u,s,d;};struct Block{S allowed=-1;bool certified=true;int start,end;vector<std::pair<int,int>> gr;vector<std::pair<int,U>> vr;vector<Step> moves;uint64_t edges=0,cs=0;};
int last_oracle_fork=-1;
struct Tot{uint64_t actual_post_complete=0,actual_post_skip=0,blocks=0,cert=0,hit=0,skips=0,es=0,cs=0,edges=0,cand=0,dep=0,gr=0,vr=0,bytes=0,lab_fail=0,vol_fail=0;double sec;};
struct Rat{int64_t p,q;};struct State{
 const Graph&G;vector<int>group,seen,target,gh,vh,out;vector<U>vol,ls;int stamp=0;
 State(const Graph&g):G(g),group(g.n),seen(g.n,-1),gh(g.n,-1),vh(g.n,-1),vol(g.deg),ls(g.n){std::iota(group.begin(),group.end(),0);out.resize(2*g.n);}
 template<bool build>void visit(int ev,Rat a,Rat b,Block&z,Tot&t){int x=ev%G.n,src=group[x];++stamp;
 auto gr=[&](int u){if constexpr(build)if(!record_rows&&gh[u]!=z.start){gh[u]=z.start;z.gr.emplace_back(u,group[u]);}return group[u];};
 auto vr=[&](int c){if constexpr(build)if(!record_rows&&vh[c]!=z.start){vh[c]=z.start;z.vr.emplace_back(c,vol[c]);}return vol[c];};
 gr(x);target.clear();target.push_back(src);seen[src]=stamp;ls[src]=0;
 for(int p=G.head[x];p<G.head[x+1];++p){int c=gr(G.other[p]);if(seen[c]!=stamp){seen[c]=stamp;target.push_back(c);ls[c]=0;}ls[c]+=G.w[G.cc[p]];}
 auto cmp=[&](const S& sc,int c,const S& best,int win){return win<0||sc>best||(sc==best&&(c==src||(win!=src&&c<win)));};
 std::array<S,FRONT+2> top;std::array<int,FRONT+2> who;int used=0; S best,bst,runner;int win=-1,wb=-1;bool rr=false;
 for(auto c:target){if constexpr(build)if(bloom_on)bf[ev].add(c);S act=G.T*S(ls[c]),pen=S(G.deg[x])*S(vr(c)-(c==src?G.deg[x]:0)),ss=act*a.q-pen*a.p;if(cmp(ss,c,best,win)){best=ss;win=c;}
  if constexpr(build)if(z.certified||record_rows){S sb=act*b.q-pen*b.p;
 if(near_on){int j=used;if(j<FRONT+2||cmp(sb,c,top[j-1],who[j-1])){if(j==FRONT+2)--j;else ++used;
  while(j&&cmp(sb,c,top[j-1],who[j-1])){top[j]=top[j-1];who[j]=who[j-1];--j;}top[j]=sb;who[j]=c;}}
 if(cmp(sb,c,bst,wb)){if(wb>=0){runner=bst;rr=true;}bst=sb;wb=c;}else if(!rr||sb>runner){runner=sb;rr=true;}}}
 if constexpr(build){
 if(near_on){auto&f=near_info[ev];f.n=std::max(0,used-1);for(int i=0;i<f.n;++i){f.who[i]=who[i+1];f.gap[i]=bst-top[i+1];}}
 if(record_rows){rc[ev]={rr?bst-runner:S(0),bst,ls[win],src,win,rr,wb==win};}
 if(margin_on && !record_rows && z.certified && win==wb && rr && b.p>0){S diff=bst-runner;S den=S(b.p)*S(G.deg[x]);
 // Integer spread 0 is handled by the tie rule. For a positive spread require strict margin.
 S lim=(diff>0?(diff-1)/den:S(0));if(z.allowed<0||lim<z.allowed)z.allowed=lim;}
 if(z.certified&&win!=wb){
 
 z.certified=false;}z.cs+=target.size();z.edges+=G.head[x+1]-G.head[x];}
 t.cand+=target.size();t.edges+=G.head[x+1]-G.head[x];
 if(win!=src){if constexpr(build)z.moves.push_back({x,src,win});group[x]=win;vol[src]-=G.deg[x];vol[win]+=G.deg[x];}
 out[ev]=win;
 }
 bool check(const Block&z,Tot&t){if(!z.certified)return false;++t.cert;for(auto [v,x]:z.gr){++t.dep;if(group[v]!=x){++t.lab_fail;return false;}}if(!margin_on){for(const auto& [v,x]:z.vr){++t.dep;if(vol[v]!=x){++t.vol_fail;return false;}}return true;}
 bool init=false;V mi=0,ma=0;for(const auto& [v,x]:z.vr){++t.dep;V delta=V(vol[v])-V(x);if(!init){mi=ma=delta;init=true;}else{mi=std::min(mi,delta);ma=std::max(ma,delta);}if(z.allowed>=0&&S(ma-mi)>z.allowed){++t.vol_fail;return false;}}return true;}
};
enum method{reference,build,replay};
template<method M>Tot run(State&s,Rat a,Rat b,int bs,vector<Block>&blocks,const vector<int>&old){
 Tot t{};auto clock=C::now();int k=0;
 for(int sw=0;sw<2;++sw)for(int start=sw*s.G.n;start<(sw+1)*s.G.n;start+=bs,++k){Block temp;
  if constexpr(M==build)blocks.emplace_back();
  Block& z=M==reference?temp:blocks[k];if constexpr(M!=replay){z.start=start;z.end=std::min(start+bs,(sw+1)*s.G.n);}++t.blocks;
  if constexpr(M==replay)if(s.check(z,t)){++t.hit;if(z.start>last_oracle_fork){t.actual_post_complete+=(z.end-z.start==bs);t.actual_post_skip+=z.end-z.start;}else if(z.end>last_oracle_fork+1)t.actual_post_skip+=(z.end-last_oracle_fork-1);
   t.skips+=z.end-z.start;t.es+=z.edges;t.cs+=z.cs;
   for(auto m:z.moves){if(s.group[m.u]!=m.s)throw std::runtime_error("source");s.group[m.u]=m.d;s.vol[m.s]-=s.G.deg[m.u];s.vol[m.d]+=s.G.deg[m.u];}
   std::copy(old.begin()+z.start,old.begin()+z.end,s.out.begin()+z.start);continue;}
  for(int ev=z.start;ev<z.end;++ev)s.visit<M==build>(ev,a,b,z,t);
  if constexpr(M==build){t.cert+=z.certified;t.gr+=z.gr.size();t.vr+=z.vr.size();t.bytes+=z.gr.size()*sizeof(z.gr[0])+z.vr.size()*sizeof(z.vr[0])+z.moves.size()*sizeof(Step);}
 }
 t.sec=std::chrono::duration<double>(C::now()-clock).count();return t;}
vector<int> oracle(const char*f,int n){std::ifstream a(f,std::ios::binary);if(!a)throw std::runtime_error("oracle missing");vector<int> z(2*n,-1),gr(n);std::iota(gr.begin(),gr.end(),0);I row[4];while(a.read((char*)row,16)){auto [sw,u,s,d]=row;if(sw<0||u<0||sw>=2||u>=n||d<0||d>=n||s!=gr[u]||z[sw*n+u]!=-1)throw std::runtime_error("oracle row");z[sw*n+u]=d;gr[u]=d;}std::iota(gr.begin(),gr.end(),0);for(int j=0;j<2*n;++j){int u=j%n;if(z[j]<0)z[j]=gr[u];gr[u]=z[j];}return z;}
void check(const State&s,const vector<int>& oracle){if(s.out!=oracle)throw std::runtime_error("trajectory mismatch");}
#include "margin_main.inc"
