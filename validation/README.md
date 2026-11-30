# Beta 10 validation · Beta 10 验证记录

## Full-path benchmark · 完整路径计时

The frozen shared nearest-neighbor graph contains 1,000 healthy fibroblasts and 45,159 undirected off-diagonal edges. The Simple engine used four workers, `k=20`, split points 0.5, 1 and 2, and `r_max=Inf, max_clusters=Inf`. The graph SHA-256 is `00b085dce09e4b2a8f21092f574c3bfa6483a0ce85bd193f74584de669c777ec`. The frozen reference result SHA-256 is `756dfb77e22009e3eb6c9832a22f72fe16dbd140b71f98ffbd4666c916399c32`.

- **Beta 5 (0.3.1.9005)** took 215.05 s in the original historical run using `weights="jaccard"`. It returned 2,796 partitions and 2,882 intervals. [Original timing row](beta5-historical-run.tsv)
- **Beta 9 (0.3.1.9009)** took 15.00, 14.97 and 15.05 s, with a median of 15.00 s. **Beta 10 (0.3.1.9010)** took 12.50, 12.58 and 12.84 s, with a median of 12.58 s. Windows R 4.6.0 ran each public `EnumerateLouvain()` call in a fresh R process. These versions used `weights="auto"`, with measured edge error zero. Each of the three rounds also included an intermediate build, labeled `packed` in the timing file. All nine runs matched the reference memberships, interval endpoints and their inclusion flags, classical modularity and tied recommendations. [Nine timings with DLL checksums](benchmark1000.tsv)
- **Endpoint optimization.** On this graph the new crossing test reduced the number of intersections computed from 523,193 to 9,427. Across 5,950 paired calls on identical search states, both methods returned the same winning targets and exact boundaries. Cumulative time in that routine across four workers fell from 0.143763 to 0.0224423 s. [Intersection counts](crossings/endpoint_counts.tsv) · [Paired routine timings](crossings/same-envelope-summary.tsv)

冻结图含 1,000 个健康成纤维细胞和 45,159 条非对角无向边。各次完整路径枚举均使用四个工作进程、`k=20`、相同分割点，并保留所有群数。Beta 5 的 215.05 秒来自严格 Jaccard 模式的一次历史记录。Beta 9 和 Beta 10 在自动权重模式各交错运行三次，边权误差为零，中位耗时分别为 15.00 秒和 12.58 秒。各版本均得到 2,796 种划分和 2,882 段区间。Beta 9、Beta 10 和中间构建的九次运行还逐项核对了成员、端点及其归属、评分和并列推荐。

## Package tests · 软件检验

- The frozen source passed `R CMD check --no-manual --no-build-vignettes` on Windows x64 with R 4.6.0. All seven test scripts ran. The public log omits its machine-specific log-directory header. [Package check](R-CMD-check.log) · [Test source](../SUNLouvainPath/tests/)
- The independent Python `Fraction` reference supplied 35 automatic-projection cases. Public API results matched the selected `k`, selection method and per-edge codes. A separate set of 63 small-graph comparisons matched all four reference tables. [Oracle implementation](projection_oracle.py) · [35 test cases](projection-cases.json) · [API comparison](check_projection_oracle.R) · [Projection results](projection-oracle.txt) · [Small-graph results](small-final.txt)
- Installing the released Windows binary in a fresh temporary R library reproduced the 10-cell example (12 partitions, 12 intervals) and HESC (498 cells, 975 partitions, 992 intervals). On HESC, the default cap of 101 clusters retained 303 partitions. `VerifyLouvainExample()` checks exact reference tables for the full paths. The automatic-projection smoke script also checks that the three-cell decimal example maps 0.36 to 1/3. [Example script](installed_examples.R) · [Recorded output](installed-examples.txt)
- With pinned Lean and mathlib 4.19.0, the Simple projection checker rebuilt 22 modules. The separate Leiden project rebuilt all 14 modules and passed its six executable checks. [Lean build record](lean-check.txt) · [Build instructions](../proofs/README.md)

Windows x64、R 4.6.0 下，源码包通过 `R CMD check`，七套包内测试全部运行。独立有理数参照覆盖 35 组选表样例，另有 63 组小图对照。重新安装 Windows 包后，十细胞示例得到 12 种划分、12 段区间。HESC 完整路径得到 975 种划分、992 段区间，使用默认 101 群上限则得到 303 种划分。内置示例只需安装包即可运行。
