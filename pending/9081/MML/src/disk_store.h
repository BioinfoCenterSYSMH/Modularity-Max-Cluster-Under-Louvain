#ifndef MML_DISK_STORE_H
#define MML_DISK_STORE_H

#include <cstdio>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>
#if defined(_WIN32)
#include <filesystem>
#endif

// Private to the R path translation unit. The binary file stores the original
// one-based int32 labels column by column, in little-endian order. The in-RAM
// index holds one fingerprint and a small amount of metadata per partition.
namespace mml_on_disk {
using namespace mml_path_common;
static_assert(sizeof(int) == 4, "MML disk storage requires 32-bit R integers");

struct Closer {
    void operator()(std::FILE* f) const { if (f) std::fclose(f); }
};
using Stream = std::unique_ptr<std::FILE, Closer>;

inline Stream open_stream(const std::string& file, bool create) {
    if (file.empty() || file.find('\0') != std::string::npos)
        Rcpp::stop("Invalid MML partition filename.");
#if defined(_WIN32)
    auto path = std::filesystem::u8path(file);
    Stream f(::_wfopen(path.c_str(), create ? L"w+bx" : L"rb"));
#else
    Stream f(std::fopen(file.c_str(), create ? "w+bx" : "rb"));
#endif
    if (!f) Rcpp::stop(create ? "Cannot create a new MML partition file. Check the path, permissions and existing files."
                              : "Cannot open the MML partition file for reading.");
    return f;
}

inline void position(std::FILE* f, int n, std::size_t idx) {
    const std::uint64_t stride = static_cast<std::uint64_t>(n) * 4;
    if (n <= 0 || idx >= static_cast<std::uint64_t>(INT64_MAX) / stride)
        Rcpp::stop("MML partition file exceeds addressing limits.");
    const std::uint64_t offset = stride * idx;
#if defined(_WIN32)
    const int rc = ::_fseeki64(f, static_cast<std::int64_t>(offset), SEEK_SET);
#else
    if (offset > static_cast<std::uint64_t>(std::numeric_limits<off_t>::max()))
        Rcpp::stop("MML partition file exceeds this system's seek limit.");
    const int rc = ::fseeko(f, static_cast<off_t>(offset), SEEK_SET);
#endif
    if (rc) Rcpp::stop("Cannot seek in the MML partition file.");
}

inline bool big_endian() {
    const std::uint32_t v = 1;
    return *reinterpret_cast<const unsigned char*>(&v) == 0;
}
inline void swap_words(int* p, int n) {
    auto b = reinterpret_cast<unsigned char*>(p);
    for (int i = 0; i < n; ++i, b += 4) {
        std::swap(b[0], b[3]); std::swap(b[1], b[2]);
    }
}
inline void load(std::FILE* f, int n, std::size_t idx, int* p) {
    position(f, n, idx);
    if (std::fread(p, 4, n, f) != static_cast<std::size_t>(n))
        Rcpp::stop("Truncated or unreadable MML partition file.");
    if (big_endian()) swap_words(p, n);
}

// Fingerprints select possible matches only. Compare the entire vector on disk
// before reusing an ID, even if the candidate has the same exact modularity.
inline std::uint64_t fingerprint(const int* p, int n, int& k) {
    std::uint64_t hash = UINT64_C(14695981039346656037);
    k = 0;
    for (int i = 0; i < n; ++i) {
        if (p[i] < 1 || p[i] > n) Rcpp::stop("Invalid MML member label.");
        k = std::max(k, p[i]);
        hash = (hash ^ static_cast<unsigned>(p[i])) * UINT64_C(1099511628211);
    }
    return hash;
}

struct Store {
    const int n;
    Integer total;
    Stream file;
    std::unordered_multimap<std::uint64_t, int> index;
    std::vector<std::uint64_t> hashes;
    std::vector<int> counts;
    std::vector<Integer> scores;
    std::vector<Segment> segments;
    Labels scratch;
    bool at_end = true;

    Store(int n_, const std::string& t, const std::string& path)
        : n(n_), total(decimal_integer(t)), file(open_stream(path, true)) {}

    int intern(const int* p, const Integer& num) {
        if (!file) Rcpp::stop("MML disk writer already closed.");
        int k;
        const auto hash = fingerprint(p, n, k);
        auto matches = index.equal_range(hash);
        for (auto it = matches.first; it != matches.second; ++it) {
            const int id = it->second;
            scratch.resize(n);
            load(file.get(), n, id - 1, scratch.data());
            at_end = false;
            if (!std::equal(scratch.begin(), scratch.end(), p)) continue;
            if (scores[id - 1] != num) Rcpp::stop("Conflicting exact scores for an identical partition.");
            return id;
        }
        if (counts.size() >= static_cast<std::size_t>(INT_MAX))
            Rcpp::stop("Too many MML partitions for integer identifiers.");
        if (!at_end) position(file.get(), n, counts.size());
        if (big_endian()) {
            scratch.assign(p, p + n);
            swap_words(scratch.data(), n);
            p = scratch.data();
        }
        if (std::fwrite(p, 4, n, file.get()) != static_cast<std::size_t>(n))
            Rcpp::stop("MML partition write failed. Check free disk space.");
        at_end = true;
        const int id = static_cast<int>(counts.size()) + 1;
        index.emplace(hash, id);
        counts.push_back(k);
        scores.push_back(num);
        hashes.push_back(hash);
        return id;
    }

    void segment(const std::vector<int>& map, int id, const std::string& l,
                 const std::string& h, bool lc, bool hc) {
        if (id < 1 || static_cast<std::size_t>(id) > map.size()) Rcpp::stop("Invalid MML partition ID.");
        append(segments, map[id - 1], l, h, lc, hc);
    }

    Rcpp::List finish() {
        if (!file) Rcpp::stop("MML disk writer already closed.");
        if (std::fclose(file.release())) Rcpp::stop("Cannot finish writing MML partitions. Check free disk space.");
        decltype(index)().swap(index);
        Labels().swap(scratch);
        const std::size_t count = counts.size();
        Rcpp::CharacterVector sums(count), exact(count, NA_STRING);
        Rcpp::NumericVector modularity(count, NA_REAL);
        Rcpp::LogicalVector best(count, NA_LOGICAL);
        Integer den = total * total;
        Integer top = count ? *std::max_element(scores.begin(), scores.end()) : Integer(0);
        for (std::size_t j = 0; j < count; ++j) {
            if (!(j & 255)) Rcpp::checkUserInterrupt();
            sums[j] = std::to_string(hashes[j]);
            if (total > 0) {
                Rational q(scores[j], den);
                exact[j] = q.str();
                modularity[j] = q.convert_to<double>();
                best[j] = scores[j] == top;
            }
        }
        return Rcpp::List::create(
            Rcpp::_["scores"] = Rcpp::DataFrame::create(
                Rcpp::_["modularity"] = modularity, Rcpp::_["modularity_exact"] = exact,
                Rcpp::_["is_max"] = best),
            Rcpp::_["recommendation"] = recommend(segments, best),
            Rcpp::_["intervals"] = interval_frame(segments),
            Rcpp::_["cluster_counts"] = Rcpp::wrap(counts),
            Rcpp::_["checksums"] = sums);
    }
};

inline Store& checked(const Rcpp::XPtr<Store>& a) {
    if (!a || !a->file) Rcpp::stop("Inactive MML disk writer.");
    return *a;
}
} // namespace mml_on_disk

inline SEXP disk_open(int n, std::string total, std::string file) {
    if (n <= 0) Rcpp::stop("MML disk storage requires a positive vertex count.");
    using mml_on_disk::Store;
    return Rcpp::XPtr<Store>(new Store(n, total, file), true);
}

inline Rcpp::IntegerVector disk_add(SEXP ptr, Rcpp::List block) {
    Rcpp::XPtr<mml_on_disk::Store> handle(ptr);
    auto& a = mml_on_disk::checked(handle);
    Rcpp::List cols = block["membership"];
    Rcpp::CharacterVector num = block["numerators"];
    if (num.size() != cols.size()) Rcpp::stop("Mismatch in MML score counts.");
    std::vector<int> ids(cols.size());
    for (R_xlen_t j = 0; j < cols.size(); ++j) {
        Rcpp::checkUserInterrupt();
        Rcpp::IntegerVector c = cols[j];
        if (c.size() != a.n) Rcpp::stop("Mismatch in MML cell count.");
        ids[j] = a.intern(c.begin(), mml_path_common::Integer(Rcpp::as<std::string>(num[j])));
    }
    Rcpp::DataFrame f = block["intervals"];
    Rcpp::IntegerVector id = f["partition"];
    Rcpp::CharacterVector lo = f["lower"], hi = f["upper"];
    Rcpp::LogicalVector lc = f["lower_closed"], hc = f["upper_closed"];
    for (R_xlen_t j = 0; j < id.size(); ++j)
        a.segment(ids, id[j], Rcpp::as<std::string>(lo[j]), Rcpp::as<std::string>(hi[j]), lc[j], hc[j]);
    return Rcpp::wrap(ids);
}

inline void disk_add_native(SEXP ptr, mml_path_common::IntervalData& block) {
    Rcpp::XPtr<mml_on_disk::Store> handle(ptr);
    auto& a = mml_on_disk::checked(handle);
    if (block.partitions.size() != block.numerators.size())
        Rcpp::stop("Mismatch in MML native score counts.");
    std::vector<int> ids(block.partitions.size());
    for (std::size_t j = 0; j < ids.size(); ++j) {
        Rcpp::checkUserInterrupt();
        auto labels = std::move(block.partitions[j]);
        if (labels.size() != static_cast<std::size_t>(a.n)) Rcpp::stop("Mismatch in MML cell count.");
        for (int& v : labels) {
            if (v < 0 || v >= a.n) Rcpp::stop("Invalid native label.");
            ++v;
        }
        ids[j] = a.intern(labels.data(), block.numerators[j]);
    }
    for (const auto& s : block.segments)
        a.segment(ids, s.id, s.lower, s.upper, s.left_closed, s.right_closed);
}

inline Rcpp::List disk_finish(SEXP ptr) {
    Rcpp::XPtr<mml_on_disk::Store> handle(ptr);
    return mml_on_disk::checked(handle).finish();
}

inline Rcpp::IntegerVector disk_read(std::string file, int n, int index, std::string checksum) {
    if (n < 1 || index < 1) Rcpp::stop("Invalid MML disk index.");
    auto stream = mml_on_disk::open_stream(file, false);
    Rcpp::IntegerVector values = Rcpp::no_init(n);
    mml_on_disk::load(stream.get(), n, index - 1, values.begin());
    int k;
    auto hash = mml_on_disk::fingerprint(values.begin(), n, k);
    if (std::to_string(hash) != checksum) Rcpp::stop("MML partition checksum mismatch.");
    return values;
}
#endif
