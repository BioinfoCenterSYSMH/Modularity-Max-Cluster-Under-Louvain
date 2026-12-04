#ifndef MML_DIFFERENTIAL_PREFIX_H
#define MML_DIFFERENTIAL_PREFIX_H
inline bool diff_on() {
    static const bool on=[](){auto p=std::getenv("MML_DIFFERENTIAL");return p && p[0]=='1' && p[1]==0;}();
    return on;
}
// The right lane is the left lane with one fixed unit in a different slot.
// Its own membership, row caches and volume array are not materialized here.
template<bool share,class W>
bool differential_prefix(BranchState<W>& s,const BranchRange& a,const BranchRange& b,
        int pivot,int from,int to,const BranchInput<W>& in,BranchOutput<W>& out) {
    auto& work=out.scratch;
    const W dp=s.level->degree[pivot];
    std::vector<std::pair<int,W>> touched;
    { DIFF_TIME(pivot_ns);
      try {touched.reserve(s.level->diff_degree(pivot));} catch(const std::bad_alloc&){return false;}
      s.level->raw_edges(pivot,0,[&](int v,const W&w){touched.emplace_back(v,w);});
      DIFF_COUNT(pivot_edges,touched.size()); }
    // Both native graph layouts use sorted symmetric rows.
    auto pos=std::lower_bound(touched.begin(),touched.end(),s.unit,[](auto& e,int u){return e.first<u;});
    const int n=static_cast<int>(s.group.size());
    const int initial=s.unit;
    bool moved=false;
    while(s.unit<n) {
        if (((s.unit-initial)&255)==0) { poll_path_interrupt(); if(paired_worker_needed<share>()) break; }
        const int u=s.unit,src=s.group[u];
        const W du=s.level->degree[u];
        while(pos!=touched.end()&&pos->first<u)++pos;
        const int next=pos==touched.end()?n:pos->first;
        W e=next==u?pos->second:W(0);
        auto tv=[&](int c)->W{return c==from ? W(s.volume[c]-dp) : c==to ? W(s.volume[c]+dp) : s.volume[c];};
        // Use the existing monotone all-community bound for both domains.
        // Marking a larger upper bound can only make later mask tests stricter.
        s.ordered_mask.account(tv(to));
        if(next>u){
            const int end=std::min(next,u+std::min(1024,n-u));
            const int start=s.unit;
            while(s.unit<end) {
                auto k=s.ordered_mask.run(s.unit,&b.hi->portable_volume_limit,&b.hi->portable_half_limit);
                if(!k)break;
                s.unit+=std::min(static_cast<int>(k),end-s.unit);
            }
            if(s.unit!=start){DIFF_COUNT(blocks,1); DIFF_COUNT(block_nodes,s.unit-start);continue;}
        }
        auto stay=[&](bool target)->bool{
            W remain=(target?tv(src):s.volume[src])-du;
            const auto& range=target?b:a;
            if (range.lo->floor_resolution>=in.thresholds[u] && !remain) return true;
            if((!target||!e) && portable_stay::accepts(portable_stay::strength(s.stay_code[u]),remain,
                                                        &range.hi->portable_volume_limit))return true;
            if(s.inside.empty())return false;
            W own=s.inside[u];
            if(target && e) {if(src==from)own-=e;else if(src==to)own+=e;}
            return in.positive.stays(u,du,own,remain,range);
        };
        { DIFF_TIME(quick_ns);
          if(stay(false)&&stay(true)){++s.unit; DIFF_COUNT(quick,1);continue;} }
        // At a changed neighbor, derive the target row algebraically (including
        // inserted and deleted candidates). No walk of the target adjacency.
        int w=-1;
        {
            DIFF_TIME(row_ns);
            s.volume[src]-=du;
            const auto* row=!e && !a.point() && !b.point() && du!=0 ?
                s.cache.endpoint_sums(u,src,work.pending_rows) : nullptr;
            if(!row)work.collect(s);
            const int idx=row?s.cache.clean_source_position(u,src):-1;
            auto choose=[&](const BranchRange& range) {
                return row?branch_clean_winners(s,work,range,s.level->move_degree(u),*row,idx)
                          :branch_range_winners(s,work,range);
            };
            auto l=choose(a);
            if(l.first==l.second){
                if(e){
                    W eq=e;
                    if constexpr(std::is_same_v<W,Branch128>){
                        if(s.level->compact)eq=e/s.level->compact->rows[u].divisor;
                    }
                    work.links[from]-=eq;
                    if(!work.links[from] && from!=src){
                        auto it=std::find(work.targets.begin(),work.targets.end(),from);
                        if(it==work.targets.end())throw std::logic_error("missing differential source");
                        work.targets.erase(it);work.active[from]=false;
                    }
                    if(!work.active[to]){work.active[to]=true;work.targets.push_back(to);}
                    work.links[to]+=eq;
                    DIFF_COUNT(corrected_rows,1);
                }
                s.volume[from]-=dp;s.volume[to]+=dp;
                auto r=choose(b);
                s.volume[to]-=dp;s.volume[from]+=dp;
                if(l.first==r.first && l.first==r.second)w=l.first;
            }
            s.volume[src]+=du;
            if(!row)work.clear();
        }
        if(w<0){DIFF_COUNT(fail,1);break;}
        DIFF_COUNT(verified_rows,1);
        if(w!=src){moved=true;DIFF_COUNT(shared_moves,1);}
        {DIFF_TIME(apply_ns);s.apply(w);}
    }
    return moved;
}
#endif
