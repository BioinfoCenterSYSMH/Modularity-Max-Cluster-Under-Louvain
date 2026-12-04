// Research kernel. Inputs and outputs are full-graph units; no approximate comparisons.
struct ResidualFlags {
    bool enabled=false, external=false, merge=false;
    ResidualFlags(){
        const char* m=std::getenv("MML_CERT_BLOCKS");
        enabled=m && std::string(m)=="1";
        if(!enabled)return;
        const auto get=[](const char* name){
            const char* v=std::getenv(name);
            if(!v || std::string(v)=="1")return true;
            if(std::string(v)=="0")return false;
            throw std::invalid_argument(std::string(name)+" must be 0 or 1.");
        };
        external=get("MML_CERT_EXTERNAL_BOUND");merge=get("MML_CERT_CONFLICT_MERGE");
    }
};
struct ResidualStats {
    const ResidualFlags flags;
    std::atomic<unsigned long long> attempts{0}, certified{0}, too_large{0}, uncertain{0}, budget{0}, traces{0}, visits{0}, negative{0}, blocks{0}, vertices{0}, boundary_visits{0}, boundary_tests{0}, conflicts{0}, merged_certified{0};
};
namespace residual_cert {
struct Union {
    Labels p;
    explicit Union(int n):p(n,-1){}
    int find(int a){while(p[a]>=0){if(p[p[a]]>=0)p[a]=p[p[a]];a=p[a];}return a;}
    int join(int a,int b){a=find(a);b=find(b);if(a!=b){if(p[a]>p[b])std::swap(a,b);p[a]+=p[b];p[b]=a;}return -p[a];}
};
struct Block {
    Labels members;
    std::vector<std::vector<std::pair<int,const Integer*>>> exterior;
    const std::vector<Integer>* all_degree=nullptr;
    std::vector<Integer> degree, margin; // for any outside nonempty positive-degree target, score <= -margin
    std::vector<std::vector<Integer>> edges; // T*w, full graph T
};
struct Counts { unsigned long long visits=0,traces=0,negative=0,external_calls=0,external_tests=0;int local=-1,foreign=-1; };
struct Line {Integer a,b; int c;}; // a-r*b
struct Chart {
    const Rational& r; bool right;
    Integer p,q; Rational stop;
    Chart(const Rational& x,bool side,const Rational& h):r(x),right(side),p(numerator(x)),q(denominator(x)),stop(h){}
    int sign(const Integer& a,const Integer& b) const{
        Integer y=a*q-b*p;
        if(y!=0) return y.sign();
        return right ? -b.sign():0;
    }
    void future(const Integer& a,const Integer& b){
        if(!right || b<=0 || a<=0) return;
        if(a*q<=p*b || a*denominator(stop)>=numerator(stop)*b) return;
        stop=Rational(a,b);
    }
};
enum class Verdict {ok,uncertain,budget};
inline Verdict trace(const Block& B, Chart& chart, Labels& original, Counts& cnt,const ResidualFlags& flags){
    ++cnt.traces;
    auto weight=B.edges;
    auto deg=B.degree,margin=B.margin;
    original.resize(deg.size());std::iota(original.begin(),original.end(),0);
    for(;;){
        int n=deg.size();
        Labels group(n);std::iota(group.begin(),group.end(),0);
        auto vol=deg;
        bool change;
        do{change=false;
            for(int u=0;u<n;++u){
                if(++cnt.visits>2000000 || cnt.traces>100000) return Verdict::budget;
                if(!(cnt.visits&4095))poll_path_interrupt();
                int src=group[u];vol[src]-=deg[u];
                std::vector<Integer> links(n);
                for(int v=0;v<n;++v)if(v!=u)links[group[v]]+=weight[u][v];
                std::vector<Line> lines;
                for(int c=0;c<n;++c)if(c==src || links[c]!=0) lines.push_back({std::move(links[c]),deg[u]*vol[c],c});
                int h=0;for(int j=1;j<(int)lines.size();++j){
                    const Line& z=lines[j]; const Line& f=lines[h];
                    int rel=chart.sign(z.a-f.a,z.b-f.b);
                    if(rel>0 || (!rel && (z.c==src || (f.c!=src && z.c<f.c))))h=j;
                }
                const Line& win=lines[h];
                for(int j=0;j<(int)lines.size();++j)if(j!=h)chart.future(win.a-lines[j].a,win.b-lines[j].b);
                const Integer a=win.a+margin[u];
                int s=chart.sign(a,win.b);
                if(s<0 || (s==0 && win.c!=src)){
                    // Any reachable foreign community must contain at least one exterior neighbour.
                    // All other exterior marginal pair scores are nonpositive. Check each *single*
                    // neighbouring original vertex as a witness bound, using the current whole unit.
                    if(!flags.external){
                        cnt.local=cnt.foreign=-1;
                        if(flags.merge){
                            // Deliberately conservative: pick a neighbouring outside block,
                            // without asking whether it would beat the local winner.
                            for(int h=0;h<(int)original.size();++h)if(original[h]==u && !B.exterior[h].empty()){
                                cnt.local=B.members[h];cnt.foreign=B.exterior[h].front().first;break;
                            }
                        }
                        return Verdict::uncertain;
                    }
                    ++cnt.external_calls;std::map<int,Integer> single;int local=-1;
                    for(int h=0;h<(int)original.size();++h)if(original[h]==u){
                        local=B.members[h];for(const auto& [v,w]:B.exterior[h])single[v]+=*w;
                    }
                    for(const auto& [v,w]:single){
                        if(++cnt.external_tests>5000000)return Verdict::budget;
                        Integer a1=win.a-w,b1=win.b-deg[u]*(*B.all_degree)[v];
                        int s1=chart.sign(a1,b1);
                        if(s1<0 || (s1==0 && win.c!=src)){
                            cnt.local=local;cnt.foreign=v;return Verdict::uncertain;
                        }
                        chart.future(a1,b1);
                    }
                }else chart.future(a,win.b);
                if(chart.sign(win.a,win.b)<0)++cnt.negative;
                group[u]=win.c;vol[win.c]+=deg[u];change|=win.c!=src;
            }
        }while(change);
        Labels ids(n,-1);int k=0;for(int& v:group){if(ids[v]<0)ids[v]=k++;v=ids[v];}
        for(int& v:original)v=group[v];
        if(k==n)return Verdict::ok;
        std::vector<Integer> ds(k),ms(k);std::vector<std::vector<Integer>> ws(k,std::vector<Integer>(k));
        for(int u=0;u<n;++u){ds[group[u]]+=deg[u];ms[group[u]]+=margin[u];
            for(int v=0;v<u;++v)if(group[u]!=group[v]){ws[group[u]][group[v]]+=weight[u][v];ws[group[v]][group[u]]+=weight[u][v];}}
        deg=std::move(ds);margin=std::move(ms);weight=std::move(ws);
    }
}
struct Choice {Labels group;Integer gain;};
struct Events {std::map<Rational,std::vector<std::pair<int,int>>> point,after;};
inline int intern(const Block& b,Labels p,std::map<Labels,int>& seen,std::vector<Choice>& list){
    auto it=seen.emplace(p,(int)list.size());if(!it.second)return it.first->second;
    Integer gain=0;
    for(int i=0;i<(int)p.size();++i)for(int j=0;j<i;++j)if(p[i]==p[j])gain+=2*(b.edges[i][j]-b.degree[i]*b.degree[j]);
    list.push_back({std::move(p),std::move(gain)});return list.size()-1;
}
inline bool solve(const Network& g,const Integer& T,const Integer& single_score,const Rational& lo,
                  const Rational& hi,bool incl,ResidualStats& stats,IntervalData& result){
    ++stats.attempts;
    if(g.weights->input_has_diagonal || g.volume.empty() || T<=0 || hi<lo)return false;
    constexpr int cap=64; const int n=g.volume.size();
    const Integer p=numerator(lo),q=denominator(lo);
    Union uf(n);
    // Stable weight pool addresses include the general coalesced-input case.
    std::unordered_map<const Integer*,Integer> threshold, intercept;
    auto cutoff=[&](const Integer* v)->const Integer&{auto it=threshold.find(v);if(it!=threshold.end())return it->second;
        return threshold.emplace(v,(T*(*v)*q-1)/p).first->second;};
    for(int i=0;i<n;++i){
        if(!(i&511))poll_path_interrupt();
        for(auto e:g.adjacency[i].entries)if(i<e.vertex && (p==0 || g.volume[i]*g.volume[e.vertex]<=cutoff(e.weight)))
            if(uf.join(i,e.vertex)>cap){++stats.too_large;return false;}
    }
    unsigned merged=0;Counts count;
    struct Save{ResidualStats& stats;Counts& count;~Save(){stats.boundary_visits+=count.external_calls;stats.boundary_tests+=count.external_tests;}} save{stats,count};
    for(;;){
    std::vector<Block> blocks; Labels which(n,-1),pos(n,-1),lookup(n,-1);
    for(int i=0;i<n;++i){int k=uf.find(i);if(uf.p[k]==-1)continue;
        if(lookup[k]<0){lookup[k]=blocks.size();blocks.emplace_back();}
        auto& b=blocks[which[i]=lookup[k]];pos[i]=b.members.size();b.members.push_back(i);}
    Integer min_deg=0;for(const Integer& d:g.volume)if(d>0 && (min_deg==0 || d<min_deg))min_deg=d;
    unsigned long long count_active=0;
    for(auto& b:blocks){
        int k=b.members.size();count_active+=k;
        b.degree.resize(k);b.margin.resize(k);b.exterior.resize(k);b.all_degree=&g.volume;b.edges.assign(k,std::vector<Integer>(k));
        for(int x=0;x<k;++x){int u=b.members[x];const Integer& d=g.volume[u];b.degree[x]=d;
            Integer slack=p*d*min_deg;
            for(auto e:g.adjacency[u].entries){int v=e.vertex;
                auto z=intercept.find(e.weight);if(z==intercept.end())z=intercept.emplace(e.weight,T*(*e.weight)).first;
                if(which[v]==which[u])b.edges[x][pos[v]]=z->second;
                else{b.exterior[x].push_back({v,&z->second});Integer delta=p*d*g.volume[v]-q*z->second;if(delta<slack)slack=std::move(delta);}
            }
            if(slack<0)throw std::logic_error("Cross-block margin negative.");
            b.margin[x]=slack/q;
        }
    }
    Events events;events.point[lo];events.point[hi];
    std::vector<std::vector<Choice>> paths(blocks.size());bool retry=false;
    for(int bi=0;bi<(int)blocks.size();++bi){
        const auto& b=blocks[bi];std::map<Labels,int> seen;
        auto run=[&](const Rational& x,bool right,Rational& end,int& id){
            Labels lab;Chart c(x,right,hi);auto ok=trace(b,c,lab,count,stats.flags);end=c.stop;
            if(ok!=Verdict::ok){
                if(ok==Verdict::budget){++stats.budget;return false;}
                if(!stats.flags.merge || count.local<0 || count.foreign<0){++stats.uncertain;return false;}
                if(uf.find(count.local)==uf.find(count.foreign))throw std::logic_error("Invalid conflict.");
                ++stats.conflicts;
                if(merged>=24){++stats.uncertain;return false;}
                if(uf.join(count.local,count.foreign)>cap){++stats.too_large;return false;}
                ++merged;retry=true;return false;
            }
            id=intern(b,std::move(lab),seen,paths[bi]);return true;
        };
        int previous=-1;Rational x=lo;
        for(;;){
            Rational end;int at=-1,after=-1;
            if(x!=hi || incl){
                if(!run(x,false,end,at)){if(retry)break;return false;}
                if(at!=previous)events.point[x].push_back({bi,at});
            }
            if(x==hi)break;
            if(!run(x,true,end,after)){if(retry)break;return false;}
            if(after!=at)events.after[x].push_back({bi,after});
            if(!(x<end)) throw std::logic_error("Nonincreasing certified path.");
            previous=after;x=std::move(end);
        }
        if(retry)break;
    }
    if(retry)continue;
    stats.traces+=count.traces;stats.visits+=count.visits;stats.negative+=count.negative;stats.blocks+=blocks.size();stats.vertices+=count_active;
    std::set<Rational> grid;for(const auto& v:events.point)grid.insert(v.first);for(const auto& v:events.after)grid.insert(v.first);
    Integer score=single_score;
    Labels labels(n),current(blocks.size(),-1);std::iota(labels.begin(),labels.end(),0);
    auto apply=[&](const auto& changes){
        for(auto [idx,id]:changes){int old=current[idx];if(old==id)continue;
            auto& pth=paths[idx];if(old>=0)score-=pth[old].gain;score+=pth[id].gain;current[idx]=id;
            const auto& mem=blocks[idx].members;const auto& label=pth[id].group;
            for(int u=0;u<(int)mem.size();++u)labels[mem[u]]=mem[label[u]];
        }
    };
    PartitionIndex seen;int last=0;
    auto output=[&](bool dirty,const std::string& left,const std::string& right,bool lc,bool rc){
        if(dirty || !last){Labels p=canonical_structural_labels(labels);
            auto e=seen.emplace(p,next_structural_id(result.partitions.size()));last=e.first->second;
            if(e.second){result.partitions.push_back(std::move(p));result.numerators.push_back(score);}}
        append(result.segments,last,left,right,lc,rc);
    };
    for(auto it=grid.begin();it!=grid.end();++it){
        const Rational& a=*it;const auto text=a.str();
        if(a==hi && !incl)break;
        auto pch=events.point.find(a);bool dirty=pch!=events.point.end() && !pch->second.empty();
        if(dirty)apply(pch->second);output(dirty,text,text,true,true);
        if(a==hi)break;
        auto ach=events.after.find(a);dirty=ach!=events.after.end() && !ach->second.empty();
        if(dirty)apply(ach->second);output(dirty,text,std::next(it)->str(),false,false);
    }
    ++stats.certified;if(merged)++stats.merged_certified;return true;
    }
}
} // namespace residual_cert
