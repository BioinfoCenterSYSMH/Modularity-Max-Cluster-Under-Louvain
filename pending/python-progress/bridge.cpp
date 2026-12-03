#include "progress_state.h"
#include "vendor/core.inc"
#include <chrono>
#include <cstring>
#if defined(_WIN32)
#define MML_API extern "C" __declspec(dllexport)
#else
#define MML_API extern "C" __attribute__((visibility("default")))
#endif
namespace {
using Clock=std::chrono::steady_clock;
using mml_path_common::IntervalData;
using mml_path_common::Integer;
using mml_path_common::Rational;
struct Times { double graph, plan, initial, enumerate, score; };
struct SegmentRow { const char* lower; const char* upper; int id,lower_closed,upper_closed; };
struct ScoreRow { const char* exact; double value; int best; };
struct RecRow { const char* status;const char* minimum;const char* infimum;const char* witness;double approximate;int id,witness_id; };
struct NativeResult {
    int n=0,workers=0;
    IntervalData path;
    Rcpp::CharacterVector exact,cuts;
    Rcpp::NumericVector modularity;
    Rcpp::LogicalVector best;
    Rcpp::DataFrame rec;
    Times times{};
};
thread_local std::string last_error;
double seconds(Clock::time_point a,Clock::time_point b){return std::chrono::duration<double>(b-a).count();}
const char* text_or_null(const std::string& s){return s.empty()?nullptr:s.c_str();}
struct InterruptGuard {
    const std::atomic<bool>* previous;
    explicit InterruptGuard(const std::atomic<bool>* t):previous(Rcpp::token){Rcpp::token=t;}
    ~InterruptGuard(){Rcpp::token=previous;}
};
void score(NativeResult& output,const Integer& total){
    auto& path=output.path;
    const auto count=path.partitions.size();
    auto& exact=output.exact;auto& modularity=output.modularity;auto& is_best=output.best;
    exact.assign(count,NA_STRING);modularity.assign(count,NA_REAL);is_best.assign(count,NA_LOGICAL);
#include "vendor/score.inc"
    output.rec=recommend(path.segments,is_best);
}
}
MML_API void* mml_token_new(){return new(std::nothrow)mml_progress::State;}
MML_API void mml_token_stop(void* token){if(token)static_cast<mml_progress::State*>(token)->cancel.store(true);}
MML_API void mml_token_free(void* token){delete static_cast<mml_progress::State*>(token);}
MML_API void mml_watch(void* token){static_cast<mml_progress::State*>(token)->enabled=true;}
MML_API void mml_sample(void* token,std::uint64_t* out){
    auto& s=*static_cast<mml_progress::State*>(token);
    std::lock_guard<std::mutex> guard(s.guard);
    out[0]=s.stage;out[1]=s.done;out[2]=s.roots;out[3]=s.local_leaves.load(std::memory_order_relaxed);
}
MML_API const char* mml_error(){return last_error.c_str();}
MML_API const char* mml_version(){return "MML-9044-Simple-FFI-1";}
MML_API void* mml_scan(int n,const int* i,const int* j,const int* kinds,std::size_t edges,
        const double* values,const double* overlaps,std::size_t codes,int k,const char* lower,const char* upper,
        const char*const* points,std::size_t npoints,int workers,int max_clusters,void* token) noexcept {
    try {
        auto* watch=static_cast<mml_progress::State*>(token);
        last_error.clear();InterruptGuard interrupt(watch ? &watch->cancel : nullptr);
        mml_progress::Scope progress(watch && watch->enabled ? watch : nullptr);
        Rcpp::checkUserInterrupt();
        if(n<1 || workers<1 || max_clusters<0 || k<0 || !lower || !upper || (npoints&&!points) ||
           (edges&&(!i||!j||!kinds)) || (codes&&(!values||(k&&!overlaps))))
            throw std::invalid_argument("Invalid input dimensions or pointers.");
        Rcpp::NumericVector weights(codes),shared(codes);
        for(std::size_t t=0;t<codes;++t){
            if(!std::isfinite(values[t])||values[t]<=0)throw std::invalid_argument("Weights must be finite and positive.");
            weights[t]=values[t];
            if(k){
                double v=overlaps[t];
                if(!(v>=1&&v<=k&&std::floor(v)==v))throw std::invalid_argument("Invalid Jaccard overlap code.");
                shared[t]=v;
            }
        }
        Rcpp::CharacterVector split_points;
        for(std::size_t t=0;t<npoints;++t){
            if(!points[t])throw std::invalid_argument("Missing split point.");
            split_points.emplace_back(points[t]);
        }
        const auto start=resolution(lower);
        const auto requested=upper_limit(upper);
        if(requested && *requested<start)throw std::invalid_argument("The upper endpoint is below the lower endpoint.");
        int cap=max_clusters>=n?0:max_clusters;
        if(start!=0 && (workers!=1 || cap!=0 || split_points.size()!=1 || split_points[0]!="auto"))
            throw std::invalid_argument("A positive lower endpoint currently supports one worker, unlimited clusters and auto splits.");
        mml_eng::Recorder diagnostics;
        auto output=std::make_unique<NativeResult>();output->n=n;
        Integer total=0;
        auto t0=Clock::now();
        mml_progress::stage(1);
        auto graph=build_graph(n,{i,edges},{j,edges},{kinds,edges},weights,shared,k,total);
        mml_progress::stage(2);
        auto t_graph=Clock::now(),t_planned=t_graph,t_enumerate=t_graph;
        auto& result_path=output->path;int& used_workers=output->workers;auto& cuts=output->cuts;
        if(start==0){
#include "vendor/capped.inc"
        }else{
            mml_eng::position(0,0);mml_eng::set_phase(mml_eng::plan);
            StructuralPlan plan(graph,total);used_workers=1;
            t_enumerate=t_planned=Clock::now();
            mml_progress::begin(1);
            result_path=plan.scan(start,requested,requested.has_value());
            mml_progress::root_closed();
            mml_progress::stage(4);
            plan.release_scan_storage();
        }
        auto t_scan=Clock::now();mml_eng::set_phase(mml_eng::output);
        mml_progress::stage(5);
        score(*output,total);
        output->times={seconds(t0,t_graph),seconds(t_graph,t_planned),seconds(t_planned,t_enumerate),
                       seconds(t_enumerate,t_scan),seconds(t_scan,Clock::now())};
        return output.release();
    }catch(const std::exception& e){last_error=e.what();}
    catch(...){last_error="Unknown native MML error";}
    return nullptr;
}
MML_API void mml_free(NativeResult* r){delete r;}
MML_API std::size_t mml_n_parts(const NativeResult* r){return r->path.partitions.size();}
MML_API std::size_t mml_n_segments(const NativeResult* r){return r->path.segments.size();}
MML_API int mml_workers(const NativeResult* r){return r->workers;}
MML_API Times mml_times(const NativeResult* r){return r->times;}
MML_API std::size_t mml_n_cuts(const NativeResult* r){return r->cuts.size();}
MML_API const char* mml_cut(const NativeResult* r,std::size_t index){return r->cuts[index].c_str();}
MML_API SegmentRow mml_segment(const NativeResult* r,std::size_t index){
    auto& s=r->path.segments[index];return {s.lower.c_str(),s.upper.c_str(),s.id,s.left_closed,s.right_closed};
}
MML_API ScoreRow mml_score(const NativeResult* r,std::size_t index){
    return {text_or_null(r->exact[index]),r->modularity[index],r->best[index]};
}
MML_API RecRow mml_recommendation(const NativeResult* r){
    const auto& t=r->rec;
    auto text=[&](const char* field){return text_or_null(t.get<Rcpp::CharacterVector>(field)[0]);};
    return {text("status"),text("recommended_resolution"),text("infimum"),text("representative_resolution"),
            t.get<Rcpp::NumericVector>("recommended_resolution_numeric")[0],t.get<Rcpp::IntegerVector>("partition")[0],
            t.get<Rcpp::IntegerVector>("representative_partition")[0]};
}
MML_API int mml_copy_membership(NativeResult* r,int* columns,int* counts,std::size_t cells,std::size_t partitions) noexcept {
    if(!r || cells!=static_cast<std::size_t>(r->n) || partitions!=r->path.partitions.size() ||
       (partitions&&(!columns||!counts)))return 0;
    for(std::size_t k=0;k<partitions;++k){
        auto& labels=r->path.partitions[k];
        int max_id=0;
        for(std::size_t u=0;u<cells;++u){
            int label=labels[u]+1;columns[k*cells+u]=label;max_id=std::max(max_id,label);
        }
        counts[k]=max_id;
    }
    return 1;
}
