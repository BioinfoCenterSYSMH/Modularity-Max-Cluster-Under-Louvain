#ifndef MML_ENGINEERING_OBSERVER_H
#define MML_ENGINEERING_OBSERVER_H
#define MML_RESEARCH_COUNTERS 1

// Observational only. Each native thread owns one file. Two aligned records
// alternate so SIGKILL leaves the previous complete publication available.
// No shared queue, background thread, per-node files, or calls to R.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <memory>
#include <string>
#include <boost/interprocess/file_mapping.hpp>
#include <boost/interprocess/mapped_region.hpp>
#if defined(_WIN32)
# include <process.h>
# include <windows.h>
#elif defined(__linux__)
# include <unistd.h>
# include <sys/syscall.h>
#elif defined(__APPLE__)
# include <pthread.h>
# include <unistd.h>
#endif

namespace mml_eng {
using Word = std::uint64_t;
enum Phase : Word { none, entry, graph_build, plan, root_prepare, move,
    contraction, scoring, envelope, legacy_replay, pool_wait, pool_control,
    merge, output, root_cache_wait, component_thresholds, cap_bound, initial_ranges, prefix_sweep, paired_move, multi_move };
enum Field : unsigned { visits=12, roots_started, branches_received, donations_accepted,
    snapshot_budget_replays, exact_endpoint_cpp, endpoint_filter_decided, endpoint_direct,
    exact_filter_overlap, exact_filter_unavailable, exact_generic_graph, ratio_word,
    ratio_limbs, ratio_cpp, bins_limbs, bins_other, contractions, scores, envelopes,
    arm128_nodes, raw_wide_move_degrees, native_u64_nodes, arbitrary_nodes,
    max_pending_siblings, pending_siblings, ready_jobs_last, pool_waiters_last,
    exact_width_samples, sampled_proven_wide_products, last_reason, last_bits,
    last_node, last_phase, last_component, last_root, last_level, max_width,
    publications, last_event_epoch_ms, legacy_points, failed_worker,
    root_cache_builds, root_cache_lookups, legacy_comparisons, legacy_width_samples,
    legacy_proven_wide, failure_phase, failure_root, failure_component, failure_node,
    worker_bad_alloc, failure_level,
    // Slots 64..111 hold the four resolution strings.
    prefix_sweep_entries=112, prefix_sweep_leaves, prefix_sweep_visits,
    recorded_leaves, worker_new_partitions, deep_forks, deep_children,
    bucket_checked_rows, bucket_rows, bucket_offered, bucket_retained,
    clean_direct_rows, clean_direct_candidates, clean_direct_zero_source, clean_direct_splits,
    pending_rows, pending_edits, pending_old_groups, pending_new_slots,
    level_prechecks, level_certified, level_trivial,
    tiny_attempts, tiny_certified, tiny_limit, tiny_uncertain, tiny_unbounded, tiny_blocks, tiny_units,
    paired_attempts, paired_visits, paired_row_tests, paired_shared_rows, paired_merges, paired_fallbacks, paired_checkpoint_denied, paired_row_budget_denied, paired_pool_yields, paired_pool_shared_rows,
    multi_attempts, multi_groups3, multi_groups4, multi_visits3, multi_visits4, multi_shared_rows3, multi_shared_rows4, multi_prefix_shared3, multi_prefix_shared4, multi_pool_shared3, multi_pool_shared4, multi_merges, multi_width_returns, multi_state_budget_denied, multi_row_budget_denied, multi_pool_yields, multi_prefix_batches, multi_shared_rows2, multi_visits2, multi_plan_optional_peak_bytes, portable_trained, portable_stays, portable_cold_stays, portable_blocks, portable_skipped_nodes, successful_moves, scores_incremental, memo_builds, memo_hits, exact_sign, exact_fixed128, exact_fixed256, memo_skipped, majority_trained, majority_survived_external, ordered_mask_runs, ordered_mask_nodes, ordered_pair_nodes, ordered_multi_nodes };
constexpr std::size_t record_words = 191, last_word = record_words-1;
constexpr Word record_magic = 0x4d4d4c41;
static_assert(exact_sign==180 && memo_skipped==183 && majority_trained==184 && majority_survived_external==185 && ordered_mask_nodes==187 && ordered_multi_nodes==189 && ordered_multi_nodes < last_word, "telemetry counter overlaps sequence footer");
inline Word epoch_ms() noexcept {
    using namespace std::chrono;
    return static_cast<Word>(duration_cast<milliseconds>(system_clock::now().time_since_epoch()).count());
}
inline Word tid() noexcept {
#if defined(_WIN32)
    return GetCurrentThreadId();
#elif defined(__linux__)
    return static_cast<Word>(::syscall(SYS_gettid));
#elif defined(__APPLE__)
    std::uint64_t id=0;
    pthread_threadid_np(nullptr,&id);
    return id;
#else
    return 0;
#endif
}
inline Word pid() noexcept {
#if defined(_WIN32)
    return _getpid();
#elif defined(__linux__) || defined(__APPLE__)
    return getpid();
#else
    return 0;
#endif
}
struct Location {
    Word component=0, root=0, node=0, level=0;
    char lower[96]{}, upper[96]{};
};
inline void bound_text(char (&out)[96], const std::string& value) noexcept {
    const auto n=std::min<std::size_t>(94,value.size());
    std::memcpy(out,value.data(),n);
    if (n<value.size()) { out[n]='~'; out[n+1]=0; }
    else out[n]=0;
}

class Recorder;
inline thread_local Recorder* current=nullptr;
class Recorder {
    using File = boost::interprocess::file_mapping;
    using Map = boost::interprocess::mapped_region;
    std::unique_ptr<File> file;
    std::unique_ptr<Map> map;
    Word generation=0;
    int uncaught=0;
    Recorder* previous=nullptr;
    std::chrono::steady_clock::time_point next{};
    void open(const std::string& stem, int worker) {
        std::string path=stem+(worker<0 ? "-main.bin" : "-w"+std::to_string(worker)+".bin");
        // C11 exclusive create. Old diagnostics can never be overwritten.
        auto* raw=std::fopen(path.c_str(),"wbx");
        if (!raw) return;
        const std::array<unsigned char,2*record_words*sizeof(Word)> zeros{};
        const bool wrote=std::fwrite(zeros.data(),1,zeros.size(),raw)==zeros.size();
        const bool closed=std::fclose(raw)==0;
        if (!wrote || !closed) return;
        file=std::make_unique<File>(path.c_str(),boost::interprocess::read_write);
        map=std::make_unique<Map>(*file,boost::interprocess::read_write);
        words[1]=record_magic; words[2]=pid(); words[3]=tid();
        words[4]=static_cast<Word>(worker+1); words[5]=entry; words[11]=1;
        prefix=stem;
        previous=current; current=this; uncaught=std::uncaught_exceptions();
        publish();
    }
public:
    std::string prefix;
    std::array<Word,record_words> words{};
    Location location;
    // Both bound strings outlive the paired walk. Only a sample or exact-width
    // example copies their text; selecting a child is two pointer writes.
    const std::string* paired_lower = nullptr;
    const std::string* paired_upper = nullptr;
    void refresh_bounds() noexcept {
        if (paired_lower) {
            bound_text(location.lower, *paired_lower);
            bound_text(location.upper, *paired_upper);
        }
    }
    Recorder() noexcept {
        try {
            const char* dir=std::getenv("MML_ENGINEERING_DIR");
            if (!dir || !*dir) return;
            static std::atomic<Word> call{0};
            const Word id=epoch_ms()*100000+call.fetch_add(1,std::memory_order_relaxed);
            open(std::string(dir)+"/mml-"+std::to_string(pid())+"-"+std::to_string(id),-1);
        } catch (...) { /* A telemetry error never alters an optimizer result. */ }
    }
    Recorder(const Recorder* main, int worker) noexcept {
        if (main) try { open(main->prefix,worker); } catch (...) {}
    }
    Recorder(const Recorder&)=delete;
    Recorder& operator=(const Recorder&)=delete;
    ~Recorder() noexcept {
        if (current==this) {
            words[11]=(std::uncaught_exceptions()>uncaught || words[failed_worker]) ? 3 : 2;
            publish(); current=previous;
        }
    }
    void publish() noexcept {
        refresh_bounds();
        const Word seq=++generation;
        words[6]=location.component; words[7]=location.root;
        words[8]=location.node; words[9]=location.level;
        words[10]=epoch_ms(); ++words[publications];
        std::memcpy(&words[64],location.lower,96); std::memcpy(&words[76],location.upper,96);
        Word* slot=static_cast<Word*>(map->get_address())+(seq%2)*record_words;
        volatile Word* marks=slot;
        marks[0]=0; marks[last_word]=0;
        std::atomic_thread_fence(std::memory_order_seq_cst);
        std::memcpy(slot+1,words.data()+1,(record_words-2)*sizeof(Word));
        std::atomic_thread_fence(std::memory_order_seq_cst);
        marks[last_word]=seq;
        std::atomic_thread_fence(std::memory_order_seq_cst);
        marks[0]=seq;
        next=std::chrono::steady_clock::now()+std::chrono::seconds(1);
    }
    void tick() noexcept {
        if (std::chrono::steady_clock::now()>=next) publish();
    }
};
inline void add(Field f,Word count=1) noexcept { if(current) current->words[f]+=count; }
inline void tick() noexcept { if(current) current->tick(); }
inline void position(Word node_one_based,Word n) noexcept {
    if(current) { current->location.node=node_one_based; current->location.level=n; }
}
inline void example(Word reason,Word bits,int node) noexcept {
    if (!current) return;
    current->refresh_bounds();
    auto& w=current->words;
    const auto& l=current->location;
    w[last_reason]=reason; w[last_bits]=bits; w[last_node]=node<0 ? l.node : static_cast<Word>(node)+1;
    w[last_phase]=w[5]; w[last_component]=l.component; w[last_root]=l.root; w[last_level]=l.level;
    w[last_event_epoch_ms]=epoch_ms(); w[max_width]=std::max(w[max_width],bits);
    std::memcpy(&w[88],l.lower,96); std::memcpy(&w[100],l.upper,96);
    current->tick();
}
inline void bounds(const std::string& lower,const std::string& upper) noexcept {
    if (current) { bound_text(current->location.lower,lower); bound_text(current->location.upper,upper); }
}
inline void pool_state(std::size_t waiting,std::size_t ready) noexcept {
    if (current) { current->words[pool_waiters_last]=waiting; current->words[ready_jobs_last]=ready; }
}
inline void pending(std::size_t n) noexcept {
    if (current) {
        auto& w=current->words; w[pending_siblings]=n; w[max_pending_siblings]=std::max<Word>(n,w[max_pending_siblings]);
    }
}
inline void set_phase(Phase p) noexcept {
    if(current) { current->words[5]=p; current->publish(); }
}
class Stage {
    Phase prev=none;
    int entering=0;
public:
    explicit Stage(Phase p) noexcept {
        if (current) { prev=static_cast<Phase>(current->words[5]); entering=std::uncaught_exceptions(); set_phase(p); }
    }
    ~Stage() noexcept {
        if (!current) return;
        auto& w=current->words;
        if (std::uncaught_exceptions()>entering && !w[failure_phase]) {
            const auto& l=current->location;
            w[failure_phase]=w[5]; w[failure_root]=l.root; w[failure_component]=l.component;
            w[failure_node]=l.node; w[failure_level]=l.level;
        }
        set_phase(prev);
    }
};

class PairedBounds {
    Recorder* observer = current;
    const std::string& parent_lower;
    const std::string& parent_upper;
    const int entering = std::uncaught_exceptions();
public:
    PairedBounds(const std::string& low, const std::string& high) noexcept
        : parent_lower(low), parent_upper(high) { select(low, high); }
    void select(const std::string& low, const std::string& high) noexcept {
        if (observer) { observer->paired_lower = &low; observer->paired_upper = &high; }
    }
    ~PairedBounds() noexcept {
        if (!observer) return;
        if (std::uncaught_exceptions() == entering) select(parent_lower, parent_upper);
        observer->refresh_bounds();
        observer->paired_lower = observer->paired_upper = nullptr;
    }
};

// A worker can perform a donated job while waiting for children of a different
// root; restore the caller's location when returning to its own job.
struct Origin { Word root=0,component=0; };
inline Origin origin() noexcept {
    return current ? Origin{current->location.root,current->location.component} : Origin{};
}
class WorkLocation {
    Location saved{};
public:
    explicit WorkLocation(Origin ctx) noexcept {
        if (current) {
            saved=current->location;
            current->location.root=ctx.root; current->location.component=ctx.component;
            current->location.node=0; current->location.level=0;
        }
    }
    ~WorkLocation() noexcept { if (current) current->location=saved; }
};
} // namespace mml_eng
#endif
