#include <boost/multiprecision/cpp_int.hpp>
#include <fstream>
#include <vector>
#include <numeric>
#include <algorithm>
#include <iostream>
#include <map>
#include <chrono>
#include <stdexcept>
#include <array>
using U=unsigned __int128;using I=__int128;using Z=boost::multiprecision::int256_t;using namespace std;
using Clock=chrono::steady_clock;double secs(Clock::time_point t){return chrono::duration<double>(Clock::now()-t).count();}
template<class X>X val(ifstream& f){X x;f.read((char*)&x,sizeof x);if(!f)throw 1;return x;}
template<class X>vector<X> arr(ifstream&f,int n){vector<X>a(n);f.read((char*)a.data(),n*sizeof(X));if(!f)throw 1;return a;}
struct Graph{int n,m;U T;vector<int> h,v;vector<U>w,d;vector<unsigned char>cc;
 Graph(const char*file){T=Z("242556177703803292002604636").convert_to<U>();ifstream f(file,ios::binary);n=val<int>(f);m=val<int>(f);int k=val<int>(f);w=arr<U>(f,k);auto i=arr<int>(f,m),j=arr<int>(f,m);auto c=arr<unsigned char>(f,m);h.resize(n+1);d.resize(n);for(int e=0;e<m;e++){++h[i[e]+1];++h[j[e]+1];d[i[e]]+=w[c[e]];d[j[e]]+=w[c[e]];}partial_sum(h.begin(),h.end(),h.begin());auto z=h;v.resize(2*m);cc.resize(2*m);for(int e=0;e<m;e++){int a=z[i[e]]++,b=z[j[e]]++;v[a]=j[e];v[b]=i[e];cc[a]=cc[b]=c[e];}if(accumulate(d.begin(),d.end(),U(0))>T)throw 2;}
};
struct Lane{Graph&g;vector<int>gr,seen,cs;vector<U>vol,l;int tick=0;Lane(Graph&x):g(x),gr(x.n),seen(x.n),vol(x.d),l(x.n){iota(gr.begin(),gr.end(),0);}
 void collect(int u){++tick;cs.clear();auto add=[&](int c,U w){if(seen[c]!=tick){cs.push_back(c);seen[c]=tick;l[c]=0;}l[c]+=w;};add(gr[u],0);for(int e=g.h[u];e<g.h[u+1];e++)add(gr[g.v[e]],g.w[g.cc[e]]);}
 Z score(int u,int c,int p)const{return Z(g.T)*10000*Z(l[c])-Z(p)*Z(g.d[u])*Z(vol[c]-(gr[u]==c?g.d[u]:0));}
 bool pref(int c,int b,int s){return c==s||(b!=s&&c<b);}
 int win(int u,int p){int b=gr[u];Z top=score(u,b,p);for(int c:cs)if(c!=b){auto q=score(u,c,p);if(q>top||(q==top&&pref(c,b,gr[u]))){b=c;top=q;}}return b;}
 void apply(int u,int w){int s=gr[u];if(s!=w){vol[s]-=g.d[u];vol[w]+=g.d[u];gr[u]=w;}}
};
double qt(vector<double>&v,double f){return v.empty()?0:v[size_t((v.size()-1)*f)];}
int main(int argc,char**argv){if(argc!=5)return 1;Graph g(argv[1]);int p=stoi(argv[2]),q=stoi(argv[3]);string prefix=argv[4];ofstream o(prefix+".tsv"),runs(prefix+".runs"),masks(prefix+".mask",ios::binary);
 o<<"sweep\tpost\tDmean\tDmax\tVchangedMean\tRv_T_median\tRv_T_p95\tRv_T_max\tE0\tE_d_mean\tE_d_median\tE_d_p95\tE_d_max\tsame\tglobal_cert\tlocalized_cert\told_new\tneg_winner\tcold_entries\tupdate_entries\tdelta_events\tcollect_s\tmaint_s\tmade_a\tmade_b\n";
 {vector<double> clock_cost;for(int i=0;i<10001;++i){auto t=Clock::now();clock_cost.push_back(secs(t));}sort(clock_cost.begin(),clock_cost.end());ofstream c(prefix+".clock");c<<qt(clock_cost,.5)<<"\n";} Lane a(g),b(g);vector<U>E(g.n);vector<I>dv(g.n);map<I,int> hist{{0,g.n}};int D=0;bool split=false;int stretch=0;map<int,int> lengths;
 for(int lap=0;lap<512;lap++){long long post=0,dcount=0,vcount=0,dcmax=0,ez=0,same=0,global=0,local=0,newc=0,negative=0,cold=0,edit=0,ev=0,ma=0,mb=0;double coll=0,maint=0,sumE=0;vector<double>rs,es;
 for(int u=0;u<g.n;u++){int sa=a.gr[u],sb=b.gr[u];a.collect(u);auto clock=Clock::now();b.collect(u);double cc=secs(clock);int wa=a.win(u,p),wb=b.win(u,q);bool aligned=sa==sb&&wa==wb;unsigned char mask=(aligned?1:0);
 if(split){++post;coll+=cc;cold+=g.h[u+1]-g.h[u];dcount+=D;dcmax=max(dcmax,(long long)D);vcount+=g.n-(hist.count(0)?hist[0]:0);I R=hist.rbegin()->first-hist.begin()->first;rs.push_back(double(R)/double(g.T));double x=double(E[u])/double(g.d[u]);es.push_back(x);sumE+=x;ez+=E[u]==0;same+=aligned;
 if(aligned)++stretch;else if(stretch){++lengths[stretch];stretch=0;}
 bool missing=false;for(int c:b.cs)if(a.seen[c]!=a.tick){missing=true;break;}newc+=missing;negative+=b.score(u,wb,q)<0;
 bool ok=sa==sb&&(wa==sa||a.l[wa]>E[u]);bool tight=ok;
 if(ok)for(int endpoint:{p,q}){Z k=Z(endpoint)*g.d[u],wl=a.score(u,wa,endpoint);Z loss=Z(2)*g.T*10000*E[u]+k*R;for(int c:a.cs)if(c!=wa){Z margin=wl-a.score(u,c,endpoint);bool tie=a.pref(wa,c,sa);if(margin<loss||(margin==loss&&!tie))ok=false;
 Z loc=Z(2)*g.T*10000*E[u]+k*(Z(dv[wa])-dv[c]);if(margin<loc||(margin==loc&&!tie))tight=false;}
 if(E[u]&&wl-Z(2)*g.T*10000*E[u]-k*dv[wa]<=0){ok=false;tight=false;}}
 if((ok||tight)&&!aligned)throw runtime_error("unsound");global+=ok;local+=tight;if(ok)mask|=2;if(tight)mask|=4;if(!E[u])mask|=8;if(D)mask|=32;if(aligned && sa!=wa)mask|=64;mask|=16;
 }
 masks.write((char*)&mask,1);
 bool was=sa!=sb,now=wa!=wb;auto t=Clock::now();if((was||now)&&(sa!=wa||sb!=wb)){++ev;auto bump=[&](int c,I z){auto it=hist.find(dv[c]);if(--it->second==0)hist.erase(it);dv[c]+=z;++hist[dv[c]];};I d=I(g.d[u]);if(sa!=wa){bump(sa,d);bump(wa,-d);}if(sb!=wb){bump(sb,-d);bump(wb,d);}if(was!=now){D+=now?1:-1;for(int e=g.h[u];e<g.h[u+1];e++){int v=g.v[e];if(now)E[v]+=g.w[g.cc[e]];else E[v]-=g.w[g.cc[e]];}edit+=g.h[u+1]-g.h[u];}}
 if(split)maint+=secs(t);if(!aligned)split=true;ma+=sa!=wa;mb+=sb!=wb;a.apply(u,wa);b.apply(u,wb);}
 sort(es.begin(),es.end());sort(rs.begin(),rs.end());o<<lap<<'\t'<<post<<'\t'<<double(dcount)/max(1LL,post)<<'\t'<<dcmax<<'\t'<<double(vcount)/max(1LL,post)<<'\t'<<qt(rs,.5)<<'\t'<<qt(rs,.95)<<'\t'<<qt(rs,1)<<'\t'<<ez<<'\t'<<sumE/max(1LL,post)<<'\t'<<qt(es,.5)<<'\t'<<qt(es,.95)<<'\t'<<qt(es,1)<<'\t'<<same<<'\t'<<global<<'\t'<<local<<'\t'<<newc<<'\t'<<negative<<'\t'<<cold<<'\t'<<edit<<'\t'<<ev<<'\t'<<coll<<'\t'<<maint<<'\t'<<ma<<'\t'<<mb<<'\n';o.flush();
 if(!ma||!mb)break;}if(stretch)++lengths[stretch];for(auto k:lengths)runs<<k.first<<"\t"<<k.second<<"\n";
}

