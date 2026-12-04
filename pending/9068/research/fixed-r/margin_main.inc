#include <map>
#include <set>
static std::vector<uint8_t> pass;
struct RowTotals{long certified=0,post=0,checks=0,pre=0,full64=0,post64=0,failSrc=0,failRef=0,failWin=0,failNew=0,failMarg=0,edgeUpdate=0,afterVolume=0,afterLink=0,zeroTie=0;uint64_t avoid_edges=0,post_edges=0;double sec=0;};
RowTotals runmargin(State& b,const vector<int>& path,Rat beta,int first){
 const Graph&g=b.G;vector<int> ga(g.n);std::iota(ga.begin(),ga.end(),0);
 vector<V> dv(g.n,0);std::map<V,int> dc;std::set<std::pair<V,int>> neg;dc[0]=g.n;vector<U> ew(g.n);vector<vector<std::pair<int,V>>> deltas(sparse_on?g.n:0);
 auto edit=[&](int u,int c,V delta){auto& a=deltas[u];for(size_t j=0;j<a.size();++j){if(a[j].first==c){a[j].second+=delta;if(a[j].second==0){a[j]=a.back();a.pop_back();}return;}}a.emplace_back(c,delta);};
 auto get=[&](int u,int c){for(auto [a,w]:deltas[u])if(a==c)return w;return V(0);};RowTotals t;Tot scratch;
 auto bump=[&](int i,V delta){if(!delta)return;auto it=dc.find(dv[i]);if(it==dc.end())throw 21;if(--it->second==0)dc.erase(it);if(bloom_on&&dv[i]<0)neg.erase({dv[i],i});dv[i]+=delta;++dc[dv[i]];if(bloom_on&&dv[i]<0)neg.emplace(dv[i],i);};
 auto t0=C::now();
 for(int sweep=0;sweep<2;++sweep)for(int l=sweep*g.n;l<(sweep+1)*g.n;l+=64){bool all=true;int e=std::min(l+64,(sweep+1)*g.n);
 for(int ev=l;ev<e;++ev){
   int x=ev%g.n,oldA=ga[x],oldB=b.group[x],dstA=path[ev];const auto& h=rc[ev];if(oldA!=h.src||dstA!=h.win)throw 22;
   bool valid=true;U eps=ew[x];V adjW=0,maxAdj=0;if(sparse_on&&eps){adjW=get(x,dstA);for(auto [c,w]:deltas[x])maxAdj=std::max(maxAdj,w);}
   if(oldB!=oldA){valid=false;++t.failSrc;}
   else if(!h.valid){valid=false;++t.failRef;}
   else if(dstA!=oldA&&(sparse_on?V(h.links)+adjW<=0:eps>=h.links)){valid=false;++t.failWin;}
   else{
    S localLoss=sparse_on?g.T*S(beta.q)*S(maxAdj-adjW):S(2)*g.T*S(beta.q)*S(eps);
    V lower=dc.begin()->first;
    if(bloom_on && lower<0){lower=0;for(auto [z,j]:neg)if(bf[ev].may(j)){lower=z;break;}}
    S dw=beta.p*S(g.deg[x]),vLoss=S(dv[dstA]-lower)*dw;
    S loss=localLoss+vLoss;
    if(h.has && loss>0 && h.gap<=loss){
      bool rescue=near_on;
      if(near_on){const auto& f=near_info[ev];
       for(int j=0;j<std::min(f.n,FRONT);++j){int c=f.who[j];S y=(sparse_on?g.T*S(beta.q)*S((eps?get(x,c):0)-adjW):localLoss)+dw*S(dv[dstA]-dv[c]);bool pref=dstA==oldA||(c!=oldA&&dstA<c);
        if(f.gap[j]<y||(f.gap[j]==y&&!pref)){rescue=false;break;}}
       if(f.n>FRONT && f.gap[FRONT]<=loss)rescue=false;
      }
      if(!rescue){valid=false;++t.failMarg;}
    }
    // A genuinely new B candidate not present in the reference line set has
    // gain at most T*q*eps, since non-source adjusted candidate volume is >= 0.
    if(valid && eps>0 && h.wscore-localLoss-dw*S(dv[dstA])<=0){valid=false;++t.failNew;}
    if(valid){if(vLoss>0)++t.afterVolume;if(eps>0)++t.afterLink;if(h.has && h.gap==0 && loss==0)++t.zeroTie;}
   }
   if(valid){pass[ev]=1;++t.certified;t.avoid_edges+=g.head[x+1]-g.head[x];if(ev>first){++t.post;t.post_edges+=g.head[x+1]-g.head[x];}else ++t.pre;
    b.out[ev]=dstA;if(oldB!=dstA){b.group[x]=dstA;b.vol[oldB]-=g.deg[x];b.vol[dstA]+=g.deg[x];}
   }else{all=false;++t.checks;Block dummy;b.visit<false>(ev,beta,beta,dummy,scratch);}
   int dstB=b.group[x];const bool was=oldA!=oldB,now=dstA!=dstB;V d=V(g.deg[x]);
   if((oldA!=dstA||oldB!=dstB)&&(was||now)){
    if(oldA!=dstA){bump(oldA,d);bump(dstA,-d);}if(oldB!=dstB){bump(oldB,-d);bump(dstB,d);}
   }
   if(sparse_on&&(oldA!=dstA||oldB!=dstB)&&(was||now)){for(int p=g.head[x];p<g.head[x+1];++p){int y=g.other[p];V w=V(g.w[g.cc[p]]);if(was){edit(y,oldA,w);edit(y,oldB,-w);}if(now){edit(y,dstA,-w);edit(y,dstB,w);}}}
   if(was!=now){for(int p=g.head[x];p<g.head[x+1];++p){auto u=g.other[p];auto w=g.w[g.cc[p]];
     if(now)ew[u]+=w;else{if(ew[u]<w)throw 23;ew[u]-=w;}++t.edgeUpdate;}}
   ga[x]=dstA;
 }
 if(all&&e-l==64){++t.full64;if(l>first)++t.post64;}
 }
 t.sec=std::chrono::duration<double>(C::now()-t0).count();return t;
}
int main(int argc,char**argv){if(argc!=9){std::cerr<<"usage: margin graph.bin alpha beta alpha.moves beta.moves summary.csv modes global_total (resolution numerator / 10000)\n";return 1;}supplied_total=argv[8];Graph g(argv[1]);Rat a{std::atoll(argv[2]),10000},b{std::atoll(argv[3]),10000};if(a.p<0||a.p>1000000000||b.p<0||b.p>1000000000)return 2;auto oa=oracle(argv[4],g.n),ob=oracle(argv[5],g.n);vector<Block> unused;
 int first=0;while(first<2*g.n&&oa[first]==ob[first])++first;
 last_oracle_fork=first;State ar(g),br(g);auto ta=run<reference>(ar,a,a,64,unused,{});auto tb=run<reference>(br,b,b,64,unused,{});check(ar,oa);check(br,ob);
 std::ofstream o(argv[6]);o<<"scheme,ref_a_s,ref_b_s,build_s,replay_s,block_hits,skips,after_fork,post_complete_64,bytes,field_compares,labels_failed,volumes_failed,dirty_edge_updates,changed_volume_hits,changed_links_hits,source_failed,ref_failed,win_may_disappear,nonnegative_new_candidate_failed,gap_failed,zero_tie_passed,edge_entries_avoided_post,first_differing_zero_based\n";
 vector<int> order;for(char c:std::string(argv[7]))order.push_back(c-'0');
 for(int mode:order){margin_on=mode>0;record_rows=mode>=2;near_on=mode>=3;sparse_on=mode>=4;bloom_on=mode==5;if(bloom_on)bf.assign(2*g.n,Bloom{});if(near_on)near_info.resize(2*g.n);State A(g),B(g);vector<Block> blocks; if(record_rows)rc.resize(2*g.n);
  auto t1=run<build>(A,a,b,64,blocks,{});
  if(!record_rows){auto t2=run<replay>(B,b,b,64,blocks,A.out);
   // derive exact post-fork hit count without treating the old common prefix as a gain
   
   check(B,ob);if(br.group!=B.group||br.vol!=B.vol)throw 24;
   o<<(mode?"block_margin":"block_exact")<<","<<ta.sec<<","<<tb.sec<<","<<t1.sec<<","<<t2.sec<<","<<t2.hit<<","<<t2.skips<<","<<t2.actual_post_skip<<","<<t2.actual_post_complete<<","<<t1.bytes<<","<<t2.dep<<","<<t2.lab_fail<<","<<t2.vol_fail<<",,,,,,,,,,"<<first<<"\n";
  }else{pass.assign(2*g.n,0);auto q=runmargin(B,A.out,b,first);check(B,ob);if(B.group!=br.group||B.vol!=br.vol)throw 25;

   o<<(bloom_on?"row_margin_membership_filter,":sparse_on?"row_margin_sparse,":(near_on?"row_margin_top,":"row_margin,"))<<ta.sec<<","<<tb.sec<<","<<t1.sec<<","<<q.sec<<","<<q.full64<<","<<q.certified<<","<<q.post<<","<<q.post64<<","<<(rc.size()*sizeof(RCert)+(near_on?near_info.size()*sizeof(Near):0)+(bloom_on?bf.size()*sizeof(Bloom):0))<<",,,,"<<q.edgeUpdate<<","<<q.afterVolume<<","<<q.afterLink<<","<<q.failSrc<<","<<q.failRef<<","<<q.failWin<<","<<q.failNew<<","<<q.failMarg<<","<<q.zeroTie<<","<<q.post_edges<<","<<first<<"\n";}
  check(A,oa);
 }
}
