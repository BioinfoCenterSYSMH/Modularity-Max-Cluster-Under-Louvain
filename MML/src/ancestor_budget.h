#ifndef MML_ANCESTOR_BUDGET_H
#define MML_ANCESTOR_BUDGET_H

// Included after the standard library headers. Optional immutable graph holds
// and mutable parent arrays share one budget across a complete StructuralPlan.
class AncestorBytes {
    std::size_t bytes_;
public:
    explicit AncestorBytes(std::size_t initial = 0) : bytes_(initial) {}
    void allocation(std::size_t count, std::size_t width) {
        if (!count) return;
        constexpr std::size_t maximum = std::numeric_limits<std::size_t>::max();
        constexpr std::size_t overhead = 64;
        if (bytes_ > maximum - overhead || count > (maximum - overhead - bytes_) / width)
            bytes_ = maximum;
        else
            bytes_ += overhead + count * width;
    }
    template<class T> void array(const std::vector<T>& values) {
        allocation(values.capacity(), sizeof(T));
    }
    std::size_t value() const { return bytes_; }
};

#include "reverse_edge_layout.h"

struct AncestorLevelCharge {
    std::size_t bytes = 0;
    std::size_t holders = 0; // accessed under the owning plan's lock
};

class AncestorLease;
class AncestorBudget {
    friend class AncestorLease;
    mutable std::mutex gate;
    std::size_t active = 0;
    const std::size_t limit;
    std::size_t peak = 0;
    std::uint64_t requests = 0, denials = 0;
public:
    ReverseEdgeBudget reverse_edges;
    static constexpr std::size_t default_limit = 512u * 1024u * 1024u;
    static constexpr unsigned extra_levels = 8;
    static std::size_t configured_limit() {
        // The main R thread reads the environment once, before this plan starts any workers.
        const char* p = std::getenv("MML_OPTIONAL_MEMORY_MIB");
        if (!p || !*p) return default_limit;
        constexpr std::size_t mib = 1024u * 1024u;
        constexpr std::size_t max_mib = std::numeric_limits<std::size_t>::max() / mib;
        std::size_t value = 0;
        for (; *p; ++p) {
            if (*p < '0' || *p > '9')
                throw std::invalid_argument("MML_OPTIONAL_MEMORY_MIB must contain only decimal digits (MiB).");
            const std::size_t digit = static_cast<std::size_t>(*p - '0');
            if (value > max_mib / 10 || (value == max_mib / 10 && digit > max_mib % 10))
                throw std::out_of_range("MML_OPTIONAL_MEMORY_MIB exceeds the native byte-count limit.");
            value = value * 10 + digit;
        }
        return value * mib;
    }
    Rcpp::List metadata() const {
        std::lock_guard<std::mutex> lock(gate);
        return Rcpp::List::create(
            Rcpp::_["limit_mib"] = static_cast<double>(limit / (1024u * 1024u)),
            Rcpp::_["limit_bytes"] = static_cast<double>(limit),
            Rcpp::_["peak_bytes"] = static_cast<double>(peak),
            Rcpp::_["requests"] = static_cast<double>(requests),
            Rcpp::_["denials"] = static_cast<double>(denials));
    }
    explicit AncestorBudget(std::size_t bytes = default_limit) : limit(bytes) {}
    std::size_t used() const {
        std::lock_guard<std::mutex> lock(gate);
        return active;
    }
};

class AncestorLease {
    AncestorBudget& budget;
    AncestorLevelCharge* level;
    std::size_t own;
    bool held = false;
public:
    AncestorLease(AncestorBudget& shared, std::size_t own_bytes, AncestorLevelCharge* coarse)
        : budget(shared), level(coarse), own(own_bytes) {
        std::lock_guard<std::mutex> lock(budget.gate);
        const std::size_t free = budget.limit - budget.active;
        const std::size_t graph = level && !level->holders ? level->bytes : 0;
        ++budget.requests;
        if (!budget.limit || own > free || graph > free - own ||
            (level && level->holders == std::numeric_limits<std::size_t>::max())) {
            ++budget.denials;
            return;
        }
        budget.active += own + graph;
        budget.peak = std::max(budget.peak, budget.active);
        if(auto* recorder=mml_eng::current) {
            auto& high=recorder->words[mml_eng::multi_plan_optional_peak_bytes];
            high=std::max<mml_eng::Word>(high,budget.active);
        }
        if (level) ++level->holders;
        held = true;
    }
    AncestorLease(const AncestorLease&) = delete;
    AncestorLease& operator=(const AncestorLease&) = delete;
    explicit operator bool() const { return held; }
    ~AncestorLease() {
        if (!held) return;
        std::lock_guard<std::mutex> lock(budget.gate);
        budget.active -= own;
        if (level && !--level->holders) budget.active -= level->bytes;
    }
};
#endif
