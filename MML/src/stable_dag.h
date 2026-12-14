#ifndef MML_STABLE_DAG_H
#define MML_STABLE_DAG_H
// One table per worker output and original connected component. A state is
// eligible only at the beginning of a root sweep with unchanged bookkeeping.
// The compact fingerprint only locates candidates. Always compare every slot.
// The interval certificate implies the whole sweep is the identity, including
// endpoint ties. The caller still contracts, scores and records its own range.
struct StableDomain {
    Integer ln=0, ld=1, un=0, ud=1;
    bool finite=false, valid=true;
    bool covers(const BranchRange& r) const {
        return valid && ln*r.lo->den<=r.lo->num*ld &&
            (!finite || (r.hi && r.hi->num*ud<=un*r.hi->den));
    }
};
template<class W> StableDomain stable_domain(const BranchState<W>& s) {
    StableDomain bound;
    std::vector<W> sum(s.group.size());
    Labels targets;
    for(int u=0;u<static_cast<int>(s.group.size());++u) {
        if(!(u&255)) poll_path_interrupt();
        s.level->candidate_edges(u,[&](int v,const auto& weight){
            const int c=s.group[v];
            if(sum[c]==0) targets.push_back(c);
            sum[c]+=weight;
        });
        const int source=s.group[u];
        const W a=sum[source], v=s.volume[source]-s.level->degree[u], d=s.level->move_degree(u);
        for(int c:targets) if(c!=source) {
            const W& b=sum[c]; const W& w=s.volume[c];
            if(d==0 || v==w) { if(a<b) bound.valid=false; }
            else if(v<w && a<b) {
                Integer num= W(b-a), den=Integer(d)*W(w-v);
                if(num*bound.ld>bound.ln*den) { bound.ln=std::move(num); bound.ld=std::move(den); }
            } else if(v>w) {
                if(a<b) bound.valid=false;
                else {
                    Integer num=W(a-b),den=Integer(d)*W(v-w);
                    if(!bound.finite || num*bound.ud<bound.un*den) {
                        bound.finite=true;bound.un=std::move(num);bound.ud=std::move(den);
                    }
                }
            }
        }
        for(int c:targets) sum[c]=0;
        targets.clear();
        if(!bound.valid) return bound;
    }
    return bound;
}
template<class W> class StableMemo {
    struct Entry {std::uint64_t h; Labels group; std::optional<StableDomain> cert;};
    std::vector<Entry> rows;
    unsigned oldest=0;
    static std::uint64_t signature(const Labels& g) {
        std::uint64_t h=14695981039346656037ull;
        for(unsigned i=0;i<32;++i) h=(h^std::uint32_t(g[(g.size()/32)*i]))*1099511628211ull;
        return h;
    }
    static unsigned capacity(std::size_t n) {
        return n<128 ? 0 : static_cast<unsigned>(std::min<std::size_t>(16,(2u<<20)/(n*sizeof(int))));
    }
public:
    void remember(const BranchState<W>& s) {
        const auto cap=capacity(s.group.size()); if(!cap) return;
        const auto h=signature(s.group);
        for(const auto& e:rows) if(e.h==h && e.group==s.group) return;
        if(rows.size()<cap) rows.push_back({h,s.group,std::nullopt});
        else { rows[oldest]={h,s.group,std::nullopt};oldest=(oldest+1)%cap; }
    }
    bool can_skip(const BranchState<W>& s,const BranchRange& r) {
        if(rows.empty()) return false;
        const auto h=signature(s.group);
        for(auto& e:rows) if(e.h==h && e.group==s.group) {
            if(!e.cert) {
                e.cert=stable_domain(s);
#ifdef MML_RESEARCH_COUNTERS
                mml_eng::add(mml_eng::memo_builds);
#endif
            }
            if(!e.cert->covers(r)) return false;
#ifdef MML_RESEARCH_COUNTERS
            mml_eng::add(mml_eng::memo_hits);
            mml_eng::add(mml_eng::memo_skipped,s.group.size());
#endif
            return true;
        }
        return false;
    }
};
#endif
