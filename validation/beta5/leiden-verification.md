# Fixed-resolution checks for Seurat Leiden

The reference uses the C++ `Optimiser` from the installed **leidenbase 0.1.36** DLL. Its shuffle, candidate order, fast local moves, constrained refinement, graph contractions, label renumbering and iterations are upstream code. A small test-only subclass replaces its numerical `diff_move` method. For every candidate it rebuilds the whole partition and calculates its directed RB score from every edge, using integers for the numerator of

$$
Q_r(P)=W_{\mathrm{inside}}(P)-r\sum_C d^{\rm out}_C d^{\rm in}_C/M.
$$

Here $M$ is the total arc weight. At a fixed rational $p/q$ and a fixed vertex, the oracle ranks the exact gains of all candidates. It returns double codes that preserve every comparison between those candidates and with the two upstream thresholds, zero and $10\,2^{-52}$. This lets the original optimizer execute its own decisions while the test controls their arithmetic. An open gain interval between 0 and the positive threshold receives codes strictly inside that interval. Equal gains always get the same code. The optimizer uses the codes only for ordering and thresholds. Its accumulated improvement is ignored by the fixed-pass wrapper. Each query starts with the specified initial partition and a fresh upstream RNG seed.

The MML test uses the ordinary R entry point, `algorithm = 4L`, `max_clusters = Inf`, and one worker. It compares the raw optimizer labels returned by continuous enumeration at each requested resolution with the independent fixed-resolution oracle. The output includes a separate comparison with Seurat 5.5.0's native double-precision `RunLeiden` using the default leidenbase RB backend. Each exact fraction is rounded once, to the nearest binary64, before calling native Seurat. For each observed native difference, a second exact oracle query at that identical binary64 resolution distinguishes resolution conversion from native optimizer arithmetic. One-vertex inputs which the native wrapper rejects are counted separately. MML and the oracle additionally evaluate the mathematical endpoint at resolution zero.

For each fixture containing at most five cells, the Python generator lists all set partitions independently of MML. Every candidate move changes one partition into another, even on a contracted graph, when expressed as memberships of the original cells. The script crosses every pair of partition score lines, also with offsets $\pm10\,2^{-52}$ for the strict improvement test. It checks every nonnegative candidate boundary, a point in each intervening open interval and the unbounded tail. Larger fixtures use selected fixed resolutions. This is test coverage on the supplied fixtures. The theorem's domain and operation counts are specified separately in the Lean sources.

## Beta 5 results

The release ZIP was installed into a clean R library and tested on 26 graph and parameter configurations containing one to ten cells. The upstream exact oracle and MML agreed on the complete raw label vector at **2,402 of 2,402 probes**. Eleven configurations included every possible partition-line and threshold crossing, together with their intervening open intervals. The other fifteen used fixed probes on larger fixtures.

Native Seurat returned results at 2,345 of the positive-resolution comparisons. Of these, 2,337 matched the exact raw labels. All eight discrepancies changed cell membership. Four are accounted for by converting the requested rational resolution to binary64. Four persist when the oracle evaluates exactly the same binary64 input that native Seurat used. These include exact integer resolutions 1 and 2. For 31 additional positive-resolution probes on the one-cell graph, the native wrapper raised an error while MML and the oracle yielded one singleton. Resolution zero is compared only against the exact oracle. The raw output has one row per configuration in the results file and one row per discrepancy in the differences file.

## Reproduce

Use Windows R 4.6.x x64, the corresponding Rtools, Seurat 5.5.0, leidenbase 0.1.36, Rcpp, BH, Matrix, SeuratObject, Python 3, and an installed MML beta. Extract the upstream tarball to access the exact C++ headers. Its SHA-256 is `e53d949a26a5c6ffa7e4bc302b672516d35ba465611f6dd02e3ccdeda857b8a2`. [CRAN source archive](https://cran.r-project.org/src/contrib/Archive/leidenbase/leidenbase_0.1.36.tar.gz)

```powershell
Rscript --vanilla leiden-validate.R D:/path/to/R-library D:/path/to/leidenbase/src .
```

The optional environment variable `PYTHON` selects the Python 3 executable. `RCPP_CACHE_DIR` selects an existing writable cache for the small oracle DLL. The script records results in [leiden-validation.tsv](leiden-validation.tsv) and [leiden-differences.tsv](leiden-differences.tsv). It stops with an error if any MML raw cluster label differs from the exact reference.
