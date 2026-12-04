// Opt-in, separate research entry. All decisions and domain bounds are exact.
namespace cc70 {
using Wall=std::chrono::steady_clock;
using U=unsigned long long;
struct Fr {
 Integer p=0,q=1;
 Fr()=default;
 Fr(Integer a,Integer b):p(std::move(a)),q(std::move(b)){if(q<0){p=-p;q=-q;}}
 explicit Fr(const Rational& a):p(numerator(a)),q(denominator(a)){}
 static Fr inf(){return Fr(1,0);}
 std::string text()const{return q==0?"Inf":Rational(p,q).str();}
};
int cmp(const Fr&a,const Fr&b){
 if(a.q==0||b.q==0)return (a.q==0)-(b.q==0);
 if(a.q==b.q)return a.p.compare(b.p);
 return Integer(a.p*b.q).compare(Integer(b.p*a.q));
}
struct Dom {
 Fr lo,hi=Fr::inf(); bool lc=true,hc=false,ok=true;
 void low(const Fr& f,bool c){int z=cmp(f,lo);if(z>0){lo=f;lc=c;}else if(!z)lc=lc&&c;}
 void high(const Fr& f,bool c){int z=cmp(f,hi);if(z<0){hi=f;hc=c;}else if(!z)hc=hc&&c;}
 void cut(const Dom& d){if(!d.ok){ok=false;return;}low(d.lo,d.lc);high(d.hi,d.hc);}
 void cond(const Integer& a,const Integer& b,bool tie){
  // a-b*r >= 0 if tie, >0 otherwise. Keep isolated closed points.
  if(!b){if(a<0||(!a&&!tie))ok=false;return;}
  if(b>0)high(Fr(a,b),tie);else low(Fr(a,b),tie);
 }
 bool has(const Fr&r,int side)const{if(!ok)return false;int a=cmp(r,lo),b=cmp(r,hi);
  return (a>0||(a==0&&(side>0||(side==0&&lc))))&&(b<0||(b==0&&(side<0||(side==0&&hc))));}
};
// Timing slots are mutually exclusive within this kernel.
enum Part{BUILD,VERIFY,FAIL,REFRESH,TRANSFER,UPDATE,CONTRACT,SCORE,OUTPUT,SELECT,SETUP,WAIT,NST};
struct Stat { double t[NST]{}; U n[NST]{}; std::map<std::string,U> count;
 void report(Part p,Wall::time_point t0){t[p]+=std::chrono::duration<double>(Wall::now()-t0).count();++n[p];}
};
struct Timer{Stat& s;Part p;Wall::time_point a=Wall::now();~Timer(){s.report(p,a);}};
struct Limit{};
struct Config{int band=1,rich_nodes=2147483647,chunk=12, rows=1,blocks=1,coarse=1,checkpoint=1, ledger=0,audit=0,visits=3000000,entries=1500000,charts=30000;};
struct Line{int c;Integer a,b;};
struct Box{Integer a,b;}; // upper line a-r*b for every member of a bin, r>=0
struct Service{int id=-1,origin=0,last=0;U uses=0,branches=0;};
struct Row{int src=-1,w=-1,fail=0;Service use; std::vector<Line> ref,boxes,hull;Dom exact;};
struct Delta{int id;Integer v;};
struct Block{Service use;Dom d;std::vector<std::pair<int,int>> labels,writes;std::vector<Delta> vols,adds; Labels word;bool changed=false;};
struct Level{
 std::unique_ptr<Network> owner;const Network* g;Labels lift;
 std::map<Labels,int> children;
 std::vector<std::deque<Row>> rows;std::map<int,std::deque<Block>> blocks;
 Level(const Network* x,Labels l):g(x),lift(std::move(l)),rows(x->volume.size()){}
};
struct TraceRec{std::string l,h;bool lc,hc;int side;Labels actions,mode,ends,levels;};
struct UseRec{int id,branch,mode;std::string lo,hi;bool lc,hc;U start,n;};
struct Engine{
 const Network& org;const Integer& T;Config cfg;Stat stat;U used=0,work=0;int chart=0,serial=0;
 std::vector<std::unique_ptr<Level>> levels;std::vector<TraceRec> trace;std::vector<UseRec> uses;
 std::map<int,std::array<U,4>> services; // kind, creating walk, calls, distinct walks served
 struct Snap{Service use; Dom d;int lev,a;bool changed;U visits;Labels group,word,rounds,levels;std::vector<Integer> vol;};
 std::deque<Snap> snaps;U position=0;Integer rn=0,rd=1;
 std::map<int,double> making,checking;
 Fr r;int side=0;TraceRec now;
 std::vector<double> al,av;std::vector<Integer> link;Labels active,targets;int mark=0;
 explicit Engine(const Network&g,const Integer&t,Config c):org(g),T(t),cfg(c),al(g.volume.size()),av(g.volume.size()),link(g.volume.size()),active(g.volume.size(),0){
  band_ok=cfg.band && std::numeric_limits<double>::is_iec559 && T>0 && boost::multiprecision::msb(T)<128;
#ifdef __FAST_MATH__
  band_ok=false;
#endif
  Labels ids(g.volume.size());std::iota(ids.begin(),ids.end(),0);levels.emplace_back(new Level(&org,std::move(ids)));
 }
 void charge(U n){if(n>U(cfg.entries)-std::min(used,U(cfg.entries)))throw Limit{};used+=n;}
 void tick(int n){work+=n;if(work>U(cfg.visits))throw Limit{};}
 Service make(int kind){Service x;x.id=++serial;x.origin=chart;if(cfg.ledger)services[x.id]={(U)kind,(U)chart,0,0};return x;}
 void use(Service& u,int kind,const Dom& local,const Dom& upstream,U start,U n){
  ++u.uses;if(u.last!=chart){u.last=chart;++u.branches;}if(cfg.ledger){
   auto& a=services.at(u.id);a[2]=u.uses;a[3]=u.branches;
   Dom d=local;d.cut(upstream);uses.push_back({u.id,chart,kind,d.lo.text(),d.hi.text(),d.lc,d.hc,start,n});
  }
 }
 bool prefer(int x,int y,int src)const{return x==src||(y!=src&&x<y);}
 int sign(const Integer&a,const Integer&b)const{
  const Integer z=a*r.q-b*r.p;return z!=0?z.sign(): -side*b.sign();
 }
 void collect(const Network&g,int u,const Labels&grp,int src){
  if(mark==std::numeric_limits<int>::max()){std::fill(active.begin(),active.end(),0);mark=0;}++mark;
  targets.clear(); auto fresh=[&](int c){if(active[c]!=mark){active[c]=mark;targets.push_back(c);link[c]=0;}};
  fresh(src);for(auto e:g.adjacency[u].entries)if(e.vertex!=u){int c=grp[e.vertex];fresh(c);link[c]+=*e.weight;}
 }
 static std::vector<Line> envelope(std::vector<Line> x){
  // Increasing slope = decreasing nonnegative volume. Points exposed only
  // at a tie can be deleted here because this is a numerical upper bound.
  std::sort(x.begin(),x.end(),[](const Line&a,const Line&b){return a.b!=b.b?a.b>b.b:a.a>b.a;});
  std::vector<Line> h;for(auto&v:x){if(!h.empty()&&h.back().b==v.b)continue;
   while(h.size()>=2){auto&a=h[h.size()-2];auto&b=h.back();
    if((a.a-b.a)*(b.b-v.b)<(b.a-v.a)*(a.b-b.b))break;h.pop_back();}
   h.push_back(std::move(v));}return h;
 }
 void prepare(Row& c){
  std::vector<Line> rivals;for(auto&v:c.ref)if(v.c!=c.w)rivals.push_back(v);
  std::sort(rivals.begin(),rivals.end(),[](const Line&a,const Line&b){return a.b<b.b;});
  const size_t stride=(rivals.size()+3)/4;
  for(size_t i=0;i<rivals.size();i+=stride){Line z=rivals[i];
   for(size_t j=i+1;j<std::min(i+stride,rivals.size());++j)if(rivals[j].a>z.a)z.a=rivals[j].a;c.boxes.push_back(std::move(z));}
 }
 // Input contains only the source state's complete line family. There is no target-r training.
 Row train(int src,int w,const Integer&deg,const std::vector<Integer>&vol){
  Row c;c.src=src;c.w=w;c.use=make(1);const Integer a=T*link[w],b=deg*vol[w];
  for(int t:targets){c.ref.push_back({t,T*link[t],deg*vol[t]});
   const auto&v=c.ref.back();if(t!=w)c.exact.cond(a-v.a,b-v.b,prefer(w,t,src));}
  if(cfg.rows)prepare(c);return c;
 }
 bool reuse(Row&c,int src,const Integer&deg,const std::vector<Integer>&vol,Dom&d,bool& upgrade){
  upgrade=false;if(c.src!=src){++stat.count["source_changed"];return false;}if(active[c.w]!=mark){++stat.count["winner_absent"];return false;}
  Integer da=0,db=0;bool same=targets.size()==c.ref.size();int present=0;
  for(const auto&v:c.ref){bool has=active[v.c]==mark;if(has)++present;
   const Integer a=has?Integer(T*link[v.c]):Integer(0);
   const Integer b=deg*vol[v.c];same=same&&has&&a==v.a&&b==v.b;
   if(v.c!=c.w){const Integer x=a-v.a,y=b-v.b;if(x>da)da=x;if(y<db)db=y;}}
  if(same){++stat.count["unchanged_trials"];d=c.exact;return d.has(r,side);}
  const Integer a=T*link[c.w],b=deg*vol[c.w];
  // Even a newly eligible group with zero prior intercept may win. Account
  // for all such lines exactly. Membership testing below is needed only then.
  Dom base;if(present!=(int)targets.size()){
   ++stat.count["new_candidate_trials"];std::set<int> old;for(const auto&v:c.ref)old.insert(v.c);
   for(int t:targets)if(!old.count(t))base.cond(a-T*link[t],b-deg*vol[t],prefer(c.w,t,src));
  }
  auto trial=[&](const std::vector<Line>&fam){d=base;for(const auto&v:fam)
   d.cond(a-v.a-da,b-v.b-db,c.w==src);return d.has(r,side);};
  if(trial(c.boxes)){++stat.count["perturbed_box_hits"];return true;}
  if(c.fail<std::numeric_limits<int>::max())++c.fail;
  if(c.fail>=2 && !c.boxes.empty()){
   if(c.hull.empty()){upgrade=true;std::vector<Line> x;for(auto&v:c.ref)if(v.c!=c.w)x.push_back(v);c.hull=envelope(std::move(x));}
   bool h=trial(c.hull);if(h)++stat.count["perturbed_hull_hits"];return h;
  }return false;
 }
 void record(int w,int mode){if(cfg.audit){now.actions.push_back(w);now.mode.push_back(mode);}}
 // Finite whole-interval test. From the 9062 finite-endpoint filter:
 // 32 eps relative and 32 min-normal absolute bound all rounding steps.
 // For wide encodings, overlapping bounds or ties return to exact integers.
 struct ApproxScore{double value,radius;};
 bool band_ok=false;Fr cachehi;bool hi_set=false;double lo_approx=0,hi_approx=0;
 static double ratio(const Integer&p,const Integer&q){
  if(!p)return 0;
  if(boost::multiprecision::msb(p)>=1000||boost::multiprecision::msb(q)>=1000)return std::numeric_limits<double>::quiet_NaN();
  double v=p.convert_to<double>()/q.convert_to<double>();return std::isnormal(v)?v:std::numeric_limits<double>::quiet_NaN();
 }
 static double real(const Integer&x){return bounded_double(x.convert_to<Branch128>());}
 static ApproxScore approx(double link,double vol,double scale){
  const double p=scale*vol;return {link-p,32*std::numeric_limits<double>::epsilon()*(link+p)+32*std::numeric_limits<double>::min()};
 }
 static int order(const ApproxScore& a,const ApproxScore& b){const double delta=a.value-b.value,rad=a.radius+b.radius;
  return (delta>rad)-(delta< -rad);}
 void bandrow(const Network&graph,int u,Labels&g,std::vector<Integer>&vol,bool&changed,Dom&up){
  int src=g[u],w=src;const Integer&deg=graph.volume[u];
  if(!hi_set||cmp(cachehi,up.hi)!=0){cachehi=up.hi;hi_set=true;hi_approx=up.hi.q?ratio(up.hi.p,up.hi.q*T):std::numeric_limits<double>::quiet_NaN();}
  const double de=real(deg),sl=de*lo_approx,sh=de*hi_approx;
  bool fl=std::isnormal(sl)||rn==0,fh=std::isnormal(sh)||(up.hi.q&&up.hi.p==0);
  {Timer t{stat,SELECT};collect(graph,u,g,src);vol[src]-=deg;Integer h=deg*rn;
   for(int c:targets){al[c]=real(link[c]);av[c]=real(vol[c]);}
   auto best=approx(al[src],av[src],sl);
   for(int c:targets)if(c!=w){auto score=approx(al[c],av[c],sl);int z=fl?order(score,best):0;
    if(!z){Integer v=(link[c]-link[w])*rd-(vol[c]-vol[w])*h;z=v.sign();if(!z&&side)z=-Integer(vol[c]-vol[w]).sign();}
    if(z>0||(!z&&prefer(c,w,src))){w=c;best=score;}}}
  {Timer t{stat,BUILD};auto wh=approx(al[w],av[w],sh);int eliminated=0,constructed=0;
   for(int c:targets)if(vol[w]>vol[c]){
    // Strict lead at the OLD upper end suffices on any shorter continuation.
    if(fh&&order(wh,approx(al[c],av[c],sh))>0){++eliminated;continue;}
    Integer den=deg*(vol[w]-vol[c]);if(den>0){up.high(Fr(T*(link[w]-link[c]),den),prefer(w,c,src));++constructed;}
   }stat.count["band_crossings_avoided"]+=eliminated;stat.count["band_crossings_built"]+=constructed;}
  {Timer t{stat,UPDATE};vol[w]+=deg;if(w!=src){g[u]=w;changed=true;++stat.count["explicit_moves"];}record(w,0);}
 }

 void runblock(Level&L,int a,int e,Labels& g,std::vector<Integer>&vol,bool&changed,Dom&up){
  const auto& graph=*L.g;
  tick(1);
  if((!cfg.blocks && !cfg.rows)||a>=cfg.rich_nodes){
   // No row data are saved. The upstream lower endpoint already fixes the
   // probe; only future crossings can restrict its continuation.
   if(band_ok){for(int u=a;u<e;++u){tick(1);bandrow(graph,u,g,vol,changed,up);}return;}
   for(int u=a;u<e;++u){tick(1);int src=g[u],w=src;const Integer& deg=graph.volume[u];
    {Timer t{stat,SELECT};collect(graph,u,g,src);vol[src]-=deg;Integer h=deg*rn;
     for(int c:targets)if(c!=w){Integer diff=(link[c]-link[w])*rd-(vol[c]-vol[w])*h;
       int order=diff.sign();if(!order&&side)order=-Integer(vol[c]-vol[w]).sign();
       if(order>0||(!order&&prefer(c,w,src)))w=c;}}
    {Timer t{stat,BUILD};for(int c:targets)if(vol[w]>vol[c]){Integer num=link[w]-link[c],den=deg*(vol[w]-vol[c]);
      if(den>0)up.high(Fr(T*num,den),prefer(w,c,src));}}
    {Timer t{stat,UPDATE};vol[w]+=deg;if(w!=src){g[u]=w;changed=true;++stat.count["explicit_moves"];}record(w,0);}
   }return;
  }
  auto& pool=L.blocks[a];
  double block_make=0;
  if(cfg.blocks){for(auto it=pool.rbegin();it!=pool.rend();++it){auto&x=*it;
   auto st=Wall::now();bool yes=x.d.has(r,side);
   if(yes)for(auto&v:x.labels)if(g[v.first]!=v.second){yes=false;break;}
   if(yes)for(auto&v:x.vols)if(vol[v.id]!=v.v){yes=false;break;}
   if(cfg.ledger)checking[x.use.id]+=std::chrono::duration<double>(Wall::now()-st).count();stat.report(yes?VERIFY:FAIL,st);
   if(!yes)continue;
   use(x.use,2,x.d,up,position,e-a);up.cut(x.d);
   {Timer t{stat,TRANSFER};for(auto&v:x.writes)g[v.first]=v.second;for(auto&v:x.adds)vol[v.id]+=v.v;changed|=x.changed;
    if(cfg.audit)for(int w:x.word)record(w,2);}
   ++stat.count["block_hits"];stat.count["block_decisions"]+=e-a;return;}}
  Block blk;Dom intrinsic;std::set<int> touched,vid;std::map<int,int> old;std::map<int,Integer> adds;
  for(int u=a;u<e;++u){tick(1);int src=g[u],w=-1;const auto&deg=graph.volume[u];Dom local;
   {Timer t{stat,SELECT};collect(graph,u,g,src);vol[src]-=deg;}
   bool hit=false;
   if(cfg.rows)for(auto it=L.rows[u].rbegin();it!=L.rows[u].rend();++it){bool upgrade=false;auto st=Wall::now();hit=reuse(*it,src,deg,vol,local,upgrade);
    if(cfg.ledger)checking[it->use.id]+=std::chrono::duration<double>(Wall::now()-st).count();stat.report(upgrade?REFRESH:(hit?VERIFY:FAIL),st);if(hit){w=it->w;use(it->use,1,local,up,position+u-a,1);++stat.count["row_hits"];break;}}
   if(!hit){
    {Timer t{stat,SELECT};w=src;for(int c:targets)if(c!=w){
       int s=sign(T*(link[c]-link[w]),deg*(vol[c]-vol[w]));
       if(s>0||(!s&&prefer(c,w,src)))w=c;}}
    {Timer t{stat,BUILD};auto cert=train(src,w,deg,vol);local=cert.exact;if(cfg.ledger)making[cert.use.id]+=std::chrono::duration<double>(Wall::now()-t.a).count();
     if(cfg.rows){auto&ls=L.rows[u];if(ls.size()==3)ls.pop_front();charge(1+cert.ref.size());ls.push_back(std::move(cert));}}
   }
   if(!local.has(r,side))throw std::logic_error("Uncovered row probe");
   intrinsic.cut(local);up.cut(local);
   if(cfg.blocks){Timer t{stat,BUILD};touched.insert(u);for(auto edge:graph.adjacency[u].entries)touched.insert(edge.vertex);
    vid.insert(targets.begin(),targets.end());if(w!=src){old[u]=src;adds[w]+=deg;adds[src]-=deg;}blk.word.push_back(w);if(cfg.ledger)block_make+=std::chrono::duration<double>(Wall::now()-t.a).count();}
   {Timer t{stat,UPDATE};vol[w]+=deg;if(w!=src){g[u]=w;changed=true;++stat.count["explicit_moves"];}record(w,hit?1:0);}
  }
  if(cfg.blocks){Timer t{stat,BUILD};blk.d=intrinsic;blk.use=make(2);
   for(int u:touched){auto it=old.find(u);blk.labels.push_back({u,it==old.end()?g[u]:it->second});}
   for(int c:vid){auto it=adds.find(c);blk.vols.push_back({c,it==adds.end()?vol[c]:Integer(vol[c]-it->second)});}
   for(auto&v:old)blk.writes.push_back({v.first,g[v.first]});for(auto&v:adds)if(v.second!=0)blk.adds.push_back({v.first,v.second});
   blk.changed=!old.empty();charge(1+blk.labels.size()+blk.vols.size());if(pool.size()==3)pool.pop_front();if(cfg.ledger)making[blk.use.id]=block_make+std::chrono::duration<double>(Wall::now()-t.a).count();pool.push_back(std::move(blk));}
 }
 Labels walk(Dom&up){
  int id=0,begin=0;bool partial=false,changed=false;Labels group;std::vector<Integer>vol;position=0;
  if(cfg.checkpoint){
   Snap* best=nullptr;auto st=Wall::now();
   for(auto& x:snaps)if(x.d.has(r,side)&&(!best||x.visits>best->visits))best=&x;
   if(best&&cfg.ledger)checking[best->use.id]+=std::chrono::duration<double>(Wall::now()-st).count();stat.report(best?VERIFY:FAIL,st);
   if(best){auto&x=*best;use(x.use,3,x.d,up,0,x.visits);up.cut(x.d);Timer t{stat,TRANSFER};
    id=x.lev;begin=x.a;group=x.group;vol=x.vol;changed=x.changed;position=x.visits;partial=true;
    ++stat.count["checkpoint_hits"];stat.count["checkpoint_decisions"]+=position;
    if(cfg.audit){now.actions=x.word;now.mode.assign(x.word.size(),3);now.ends=x.rounds;now.levels=x.levels;}}}
  for(;;){Level&L=*levels[id];const auto&graph=*L.g;int n=graph.volume.size();
   if(!partial){group.resize(n);std::iota(group.begin(),group.end(),0);vol=graph.volume;}
   do{if(!partial)changed=false;poll_path_interrupt();
    for(int a=begin;a<n;a+=cfg.chunk){int e=std::min(a+cfg.chunk,n);bool prechanged=changed;Dom pre=up;Labels old;
     if(cfg.checkpoint)old.assign(group.begin()+a,group.begin()+e);
     runblock(L,a,e,group,vol,changed,up);
     if(cfg.checkpoint&&position&&(cmp(up.hi,pre.hi)<0||(cmp(up.hi,pre.hi)==0&&pre.hc&&!up.hc))){
      Timer t{stat,BUILD};Snap x;x.d=pre;x.lev=id;x.a=a;x.changed=prechanged;x.visits=position;x.group=group;x.vol=vol;
      for(int j=a;j<e;++j){int was=old[j-a],got=group[j];if(was!=got){x.group[j]=was;x.vol[got]-=graph.volume[j];x.vol[was]+=graph.volume[j];}}
      if(cfg.audit){x.word.assign(now.actions.begin(),now.actions.end()-(e-a));x.rounds=now.ends;x.levels=now.levels;}
      x.use=make(3);if(cfg.ledger)making[x.use.id]=std::chrono::duration<double>(Wall::now()-t.a).count();if(snaps.size()>=12)snaps.pop_front();snaps.push_back(std::move(x));++stat.count["checkpoint_builds"];}
     position+=e-a;
    }begin=0;partial=false;if(cfg.audit)now.ends.push_back(now.actions.size());
   }while(changed);
   if(cfg.audit)now.levels.push_back(now.actions.size());
   Labels canon=canonical_structural_labels(group);int count=1+*std::max_element(canon.begin(),canon.end());
   if(count==n){return L.lift;}
   Timer t{stat,CONTRACT};
   if(cfg.coarse){auto it=L.children.find(canon);if(it!=L.children.end()){id=it->second;++stat.count["coarse_hits"];continue;}}
   auto net=std::make_unique<Network>(contract(graph,canon,count));Labels lift=L.lift;for(int&v:lift)v=canon[v];
   auto next=std::make_unique<Level>(net.get(),std::move(lift));next->owner=std::move(net);id=levels.size();
   charge(n+L.lift.size());if(cfg.coarse)L.children.emplace(std::move(canon),id);levels.push_back(std::move(next));++stat.count["coarse_builds"];
  }
 }
 IntervalData scan(Dom domain){IntervalData out;PartitionIndex ids;
  for(;;){if(++chart>cfg.charts)throw Limit{};r=domain.lo;side=domain.lc?0:1;Dom certified=domain;
   Rational rho(r.p,r.q*T);rn=numerator(rho);rd=denominator(rho);lo_approx=ratio(rn,rd);now=TraceRec{};auto labels=walk(certified);
   if(!certified.has(r,side))throw std::logic_error("Uncovered upstream probe");
   if(cfg.audit){now.l=domain.lo.text();now.h=certified.hi.text();now.lc=domain.lc;now.hc=certified.hc;now.side=side;trace.push_back(std::move(now));}
   auto z=ids.try_emplace(labels,static_cast<int>(ids.size()+1));
   if(z.second){Timer t{stat,SCORE};out.numerators.push_back(classic_score(org,labels,T));out.partitions.push_back(std::move(labels));}
   append(out.segments,z.first->second,domain.lo.text(),certified.hi.text(),domain.lc,certified.hc);
   int c=cmp(certified.hi,domain.hi);if(c==0&&(!domain.hc||certified.hc))break;
   if(c>0||(!cmp(certified.hi,domain.lo)&&(!domain.lc||!certified.hc)))throw std::logic_error("Nonadvancing chart");
   domain.lo=certified.hi;domain.lc=!certified.hc;
  }
  return out;
 }
};
}
