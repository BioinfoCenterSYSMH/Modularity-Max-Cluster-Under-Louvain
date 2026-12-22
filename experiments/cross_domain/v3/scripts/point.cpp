// Experiment adapter for the closed singleton [r,r]. Only the input arrays
// survive between requests. Each call reconstructs the graph and search plan
// inside the unmodified Simple Louvain implementation in python/native/path.cpp.
#include "api.h"
#include <cmath>
#include <cstdio>
#include <iostream>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

// Declared here because the package's executable exposes [0, r_max] only.
Table enumerate_interval_cpp(int, Ints, Ints, Ints, Reals, Reals, int,
                             std::string, std::string, bool);

template<class T> std::vector<T> read_vector(std::size_t n) {
    std::vector<T> v(n);
    if (n && !std::cin.read(reinterpret_cast<char*>(v.data()), n * sizeof(T)))
        throw std::runtime_error("Incomplete graph input");
    return v;
}

int main(int argc, char** argv) {
    static_assert(sizeof(int) == 4 && sizeof(double) == 8);
    try {
#ifdef _WIN32
        if (_setmode(_fileno(stdin), _O_BINARY) == -1)
            throw std::runtime_error("Cannot use binary input");
#endif
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        if (argc != 5) throw std::invalid_argument("Expected n k n_edges n_weights");
        const int n = std::stoi(argv[1]), k = std::stoi(argv[2]);
        const int edges = std::stoi(argv[3]), codes = std::stoi(argv[4]);
        if (n < 1 || k < 1 || edges < 1 || codes < 1 || codes > k)
            throw std::invalid_argument("Expected a nonempty Jaccard graph");
        const auto i = read_vector<int>(edges), j = read_vector<int>(edges);
        const auto types = read_vector<int>(edges);
        const auto weights = read_vector<double>(codes);
        for (int e = 0; e < edges; ++e)
            if (i[e] < 1 || j[e] > n || i[e] >= j[e] || types[e] < 1 || types[e] > codes)
                throw std::invalid_argument("Invalid edge");
        // Strict Jaccard decoding, matching worker.cpp::encode(mode="jaccard").
        Reals overlap;
        for (double w : weights) {
            const double t = std::nearbyint((2.0 * k) * w / (1 + w));
            if (!(w > 0 && w <= 1) || t < 1 || t > k || t / (2.0 * k - t) != w)
                throw std::invalid_argument("Invalid Jaccard weight");
            overlap.push_back(t);
        }
        std::string r;
        while (std::getline(std::cin, r)) {
            const auto out = enumerate_interval_cpp(n, i, j, types, weights, overlap, k, r, r, true);
            const auto& m = out.get<Matrix>("membership");
            const auto& s = out.get<Table>("intervals");
            const auto& q = out.get<Table>("scores").get<Strings>("modularity_exact");
            if (m.rows != static_cast<std::size_t>(n) || m.cols != 1 ||
                s.get<Ints>("partition") != Ints{1} || s.get<Strings>("lower") != Strings{r} ||
                s.get<Strings>("upper") != Strings{r} || s.get<Ints>("lower_closed") != Ints{1} ||
                s.get<Ints>("upper_closed") != Ints{1} || q.size() != 1 || q.front().empty())
                throw std::runtime_error("Expected one closed point and one exact Q");
            std::cout << r << '\t' << q.front();
            for (int v : *m.data) std::cout << ' ' << v;
            std::cout << std::endl;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "mml-point: " << e.what() << '\n';
        return 1;
    }
}
