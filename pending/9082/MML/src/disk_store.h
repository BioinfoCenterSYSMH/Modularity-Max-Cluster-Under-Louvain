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
#else
#include <sys/types.h>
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

// Check the *end* of the column before multiplication, including sequential
// appends which need no seek. A representable starting offset is not enough.
inline std::uint64_t column_end(int n, std::size_t idx) {
    if (n <= 0 || static_cast<std::size_t>(n) > std::numeric_limits<std::size_t>::max()/4)
        Rcpp::stop("Invalid MML partition stride.");
    const std::uint64_t stride = static_cast<std::uint64_t>(n) * 4;
    std::uint64_t limit = INT64_MAX;
#if !defined(_WIN32)
    limit = std::min(limit, static_cast<std::uint64_t>(std::numeric_limits<off_t>::max()));
#endif
    if (idx >= limit / stride)
        Rcpp::stop("MML partition file exceeds addressing limits.");
    return stride * (static_cast<std::uint64_t>(idx) + 1);
}

inline std::uint64_t file_end(std::FILE* f) {
#if defined(_WIN32)
    if (::_fseeki64(f, 0, SEEK_END)) Rcpp::stop("Cannot seek to end of MML partition file.");
    const auto size = ::_ftelli64(f);
#else
    if (::fseeko(f, 0, SEEK_END)) Rcpp::stop("Cannot seek to end of MML partition file.");
    const auto size = ::ftello(f);
#endif
    if (size < 0 || std::ferror(f)) Rcpp::stop("Cannot check MML partition file size.");
    return static_cast<std::uint64_t>(size);
}

inline void position(std::FILE* f, int n, std::size_t idx) {
    const auto offset = column_end(n, idx) - static_cast<std::uint64_t>(n) * 4;
#if defined(_WIN32)
    const int rc = ::_fseeki64(f, static_cast<std::int64_t>(offset), SEEK_SET);
#else
    const int rc = ::fseeko(f, static_cast<off_t>(offset), SEEK_SET);
#endif
    if (rc || std::ferror(f)) Rcpp::stop("Cannot seek in the MML partition file.");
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
    if (std::fread(p, 4, n, f) != static_cast<std::size_t>(n) || std::ferror(f))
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
            if (!std::equal(scratch.begin(), scratch.end(), p)) {
                // A real hash collision is allowed; corruption of an existing
                // column must not silently create a second partition ID.
                int old_k;
                if (fingerprint(scratch.data(), n, old_k) != hash)
                    Rcpp::stop("MML partition checksum mismatch while merging.");
                continue;
            }
            if (scores[id - 1] != num) Rcpp::stop("Conflicting exact scores for an identical partition.");
            return id;
        }
        if (counts.size() >= static_cast<std::size_t>(INT_MAX))
            Rcpp::stop("Too many MML partitions for integer identifiers.");
        if (!at_end) position(file.get(), n, counts.size());
        else column_end(n, counts.size());
        if (big_endian()) {
            scratch.assign(p, p + n);
            swap_words(scratch.data(), n);
            p = scratch.data();
        }
        if (std::fwrite(p, 4, n, file.get()) != static_cast<std::size_t>(n) || std::ferror(file.get()))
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
        if (l.empty() || h.empty() || l == "Inf" || (l == h && !(lc && hc)))
            Rcpp::stop("Invalid MML interval endpoints.");
        if (segments.size() >= static_cast<std::size_t>(INT_MAX))
            Rcpp::stop("Too many MML intervals for the output table.");
        append(segments, map[id - 1], l, h, lc, hc);
    }

    Rcpp::List finish() {
        if (!file) Rcpp::stop("MML disk writer already closed.");
        // On a full filesystem the final partial buffer may fail at flush
        // even if every fwrite reported a complete element count.
        Stream last = std::move(file);
        const auto expected = counts.empty() ? UINT64_C(0) : column_end(n, counts.size() - 1);
        if ((at_end && std::fflush(last.get())) || std::ferror(last.get()) ||
            file_end(last.get()) != expected || std::fclose(last.release()))
            Rcpp::stop("Cannot finish writing MML partitions. Check file size and free disk space.");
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
// A rejected block can already have written a prefix. An exception or a user
// interrupt must leave no usable handle that can commit that partial prefix.
struct PendingBlock {
    Store& writer;
    bool done = false;
    explicit PendingBlock(Store& w) : writer(w) {}
    ~PendingBlock() { if (!done) writer.file.reset(); }
};
} // namespace mml_on_disk

inline SEXP disk_open(int n, std::string total, std::string file) {
    if (n <= 0) Rcpp::stop("MML disk storage requires a positive vertex count.");
    using mml_on_disk::Store;
    return Rcpp::XPtr<Store>(new Store(n, total, file), true);
}

inline Rcpp::IntegerVector disk_add(SEXP ptr, Rcpp::List block) {
    Rcpp::XPtr<mml_on_disk::Store> handle(ptr);
    auto& a = mml_on_disk::checked(handle);
    mml_on_disk::PendingBlock pending(a);
    Rcpp::List cols = block["membership"];
    Rcpp::CharacterVector num = block["numerators"];
    if (num.size() != cols.size() || cols.size() > INT_MAX) Rcpp::stop("Invalid MML score count.");
    std::vector<int> ids(cols.size());
    for (R_xlen_t j = 0; j < cols.size(); ++j) {
        Rcpp::checkUserInterrupt();
        if (TYPEOF(VECTOR_ELT(cols, j)) != INTSXP || Rcpp::CharacterVector::is_na(num[j]))
            Rcpp::stop("Invalid MML membership or numerator.");
        Rcpp::IntegerVector c = cols[j];
        if (c.size() != a.n) Rcpp::stop("Mismatch in MML cell count.");
        ids[j] = a.intern(c.begin(), mml_path_common::Integer(Rcpp::as<std::string>(num[j])));
    }
    Rcpp::DataFrame f = block["intervals"];
    Rcpp::IntegerVector id = f["partition"];
    Rcpp::CharacterVector lo = f["lower"], hi = f["upper"];
    Rcpp::LogicalVector lc = f["lower_closed"], hc = f["upper_closed"];
    if (id.size() > INT_MAX || lo.size() != id.size() || hi.size() != id.size() ||
        lc.size() != id.size() || hc.size() != id.size())
        Rcpp::stop("Mismatch in MML interval column lengths.");
    for (R_xlen_t j = 0; j < id.size(); ++j) {
        if (lc[j] == NA_LOGICAL || hc[j] == NA_LOGICAL ||
            Rcpp::CharacterVector::is_na(lo[j]) || Rcpp::CharacterVector::is_na(hi[j]))
            Rcpp::stop("Missing MML interval endpoints.");
        a.segment(ids, id[j], Rcpp::as<std::string>(lo[j]), Rcpp::as<std::string>(hi[j]), lc[j], hc[j]);
    }
    Rcpp::IntegerVector result = Rcpp::wrap(ids);
    pending.done = true;
    return result;
}

inline void disk_add_native(SEXP ptr, mml_path_common::IntervalData& block) {
    Rcpp::XPtr<mml_on_disk::Store> handle(ptr);
    auto& a = mml_on_disk::checked(handle);
    mml_on_disk::PendingBlock pending(a);
    if (block.partitions.size() != block.numerators.size() ||
        block.partitions.size() > static_cast<std::size_t>(INT_MAX))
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
    pending.done = true;
}

inline Rcpp::List disk_finish(SEXP ptr) {
    Rcpp::XPtr<mml_on_disk::Store> handle(ptr);
    return mml_on_disk::checked(handle).finish();
}

inline Rcpp::IntegerVector disk_read(std::string file, int n, int index, std::string checksum) {
    if (n < 1 || index < 1) Rcpp::stop("Invalid MML disk index.");
    const auto end = mml_on_disk::column_end(n, index - 1);
    auto stream = mml_on_disk::open_stream(file, false);
    // A malformed index must not force a multi-gigabyte allocation for an
    // empty/truncated file. Ordinary small columns are checked by fread.
    if (n > (1 << 20) && mml_on_disk::file_end(stream.get()) < end)
        Rcpp::stop("Truncated MML partition file.");
    Rcpp::IntegerVector values = Rcpp::no_init(n);
    mml_on_disk::load(stream.get(), n, index - 1, values.begin());
    int k;
    auto hash = mml_on_disk::fingerprint(values.begin(), n, k);
    if (std::to_string(hash) != checksum) Rcpp::stop("MML partition checksum mismatch.");
    return values;
}
#endif
