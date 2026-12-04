#ifndef MML_COARSE_STOP_H
#define MML_COARSE_STOP_H
#include "tiny_witness.h"
#include "tiny_projection.h"

enum class CoarseOutcome { stable, solved, size_limit, uncertain, unbounded };
struct CoarseCertificate {
    CoarseOutcome outcome;
    unsigned blocks = 0, units = 0;
};

// Only coarse points incident to positive pairs need storage. Build the dense
// index lazily, after the first such pair. Exit as soon as either cap is hit.
class TinyComponents {
    static constexpr int capacity = 64;
    std::array<int,capacity> parent{}, size{};
    int used = 0;
    Labels index;
    int add(int group) {
        int& i=index[group];
        if(i>=0)return i;
        if(used==capacity)return -1;
        i=used++; parent[i]=i; size[i]=1; return i;
    }
    int find(int i) {
        while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}
        return i;
    }
public:
    bool connect(int a,int b,int total) {
        if(index.empty())index.assign(total,-1);
        a=add(a); b=add(b);
        if(a<0||b<0)return false;
        a=find(a); b=find(b);
        if(a==b)return true;
        if(size[a]+size[b]>5)return false;
        parent[b]=a; size[a]+=size[b]; return true;
    }
    bool empty() const { return used==0; }
    unsigned active() const { return static_cast<unsigned>(used); }
    // Old first-encounter group order is the next level's native visit order.
    std::vector<Labels> members() {
        std::vector<Labels> blocks;
        std::array<int,capacity> assigned; assigned.fill(-1);
        for(int a=0; a<static_cast<int>(index.size()); ++a)if(index[a]>=0){
            int& id=assigned[find(index[a])];
            if(id<0){id=static_cast<int>(blocks.size());blocks.emplace_back();}
            blocks[id].push_back(a);
        }
        return blocks;
    }
};

// The converged complete sweep already certified pairs involving a unit
// alone in its former community. Compute the remaining pair weights once,
// using the old level's common units and the original full graph degrees.
template<class W>
CoarseCertificate exact_coarse_stop(const BranchLevel<W>& old, const Labels& group, const Labels& ids,
                       int count, const std::vector<W>& volume, const SimpleMoveCacheT<W>& cache,
                       const BranchRange& range, Labels& labels) {
    Labels head(count, -1), next(group.size()), slot(count);
    for(int u=static_cast<int>(group.size())-1;u>=0;--u){
        const int a=group[u]; next[u]=head[a]; head[a]=u;
        if(ids[u]>=0)slot[ids[u]]=u;
    }
    Labels merged;
    for(int a=0;a<count;++a)if(next[head[a]]>=0)merged.push_back(a);
    if(merged.size()<2)return {CoarseOutcome::stable};

    auto visit_group = [&](int a, auto offer) {
        for(int u=head[a]; u>=0; u=next[u]){
            if((u&255)==0)poll_path_interrupt();
            if(const auto* row=cache.clean_sums(u)){
                for(const auto& [target,w]:*row){
                    // Apply the row scale only when this entry is accepted.
                    offer(ids[target],[&]{return old.common_units(u,w);});
                }
            }else{
                old.raw_edges(u,0,[&](int v,const W& w){offer(group[v],[&]{return w;});});
            }
        }
    };
    const auto& lower=*range.lo;
    TinyComponents components;
    Labels position(count,-1);
    std::vector<std::pair<int,W>> sums;
    for(std::size_t i=0;i+1<merged.size();++i){
        const int a=merged[i]; sums.clear();
        visit_group(a,[&](int b,auto weight){
            if(b<=a || next[head[b]]<0)return;
            int& p=position[b];
            if(p<0){p=static_cast<int>(sums.size());sums.emplace_back(b,weight());}
            else sums[p].second+=weight();
        });
        if(sums.empty())continue;
        const Integer scale=lower.num*volume[slot[a]];
        for(const auto& [b,weight]:sums){
            if(Integer(weight)*lower.den>scale*volume[slot[b]]){
                if(!range.hi)return {CoarseOutcome::unbounded};
                if(!components.connect(a,b,count))return {CoarseOutcome::size_limit};
            }
            position[b]=-1;
        }
    }
    if(components.empty())return {CoarseOutcome::stable};

    const TinyEndpoint lo{lower.num,lower.den,range.lc?0:1};
    const TinyEndpoint hi{range.hi->num,range.hi->den,range.rc?0:-1};
    auto blocks=components.members();
    Labels representative(count,-1);
    // position has returned to -1. Mark only the block currently being
    // filled. Retain all its edges, including pairs whose score is negative.
    for(const auto& members:blocks){
        TinyBlock<W> block; block.size=static_cast<int>(members.size());
        for(int i=0;i<block.size;++i){position[members[i]]=i;block.degree[i]=volume[slot[members[i]]];}
        for(int i=0;i+1<block.size;++i){
            visit_group(members[i],[&](int b,auto weight){
                const int j=position[b];if(j>i)block.edges[i][j]+=weight();
            });
            for(int j=i+1;j<block.size;++j)block.edges[j][i]=block.edges[i][j];
        }
        std::array<int,5> local{};
        if(!tiny_witness(block,lo,hi,local))return {CoarseOutcome::uncertain};
        for(int i=0;i<block.size;++i){representative[members[i]]=members[local[i]];position[members[i]]=-1;}
    }
    // The caller's labels are changed only after every block is certified.
    tiny_project(labels,representative);
    return {CoarseOutcome::solved,static_cast<unsigned>(blocks.size()),components.active()};
}
#endif
