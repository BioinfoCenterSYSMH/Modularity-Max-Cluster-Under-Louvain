# Python and R Beta 10 parity · Python 与 R 的一致性验证

The following comparisons use the Python public API and the frozen R package 0.3.1.9010. Each result is compared by cell membership, exact interval bounds and endpoint inclusion, exact classical modularity, numerical scores, ties and recommended partition and resolution. The tests use the same input matrix and cell order.

- Ten-cell fixture, all groups and all nonnegative resolutions: 12 partitions, 12 intervals. The single-point partition at 45/17 is retained.
- HESC, 498 cells: 975 partitions and 992 intervals over all group counts. A cluster cap of 101 retains 303 partitions.
- Six frozen Seurat runs on the ten-cell graph: algorithms 1, 2 and 4, each with singleton grouping on and off. The comparisons also cover optimizer memberships before postprocessing, resolution queries, query labels, the finite cap, and the objective-2 domain.
- All 35 independent automatic Jaccard projection cases agree on the chosen dictionary, selection method and edge codes, including an exact normalized midpoint and the close comparison of maximum errors.
- A frozen 1,000-cell fibroblast SNN (45,159 undirected off-diagonal edges; SHA-256 of the input RDS `00b085dce09e4b2a8f21092f574c3bfa6483a0ce85bd193f74584de669c777ec`) returns 2,796 partitions and 2,882 intervals in Simple mode with k=20, four workers, and no cap on resolution or group count. Memberships, intervals, scores and recommendations matched the frozen R result; all 2,535,415 inherited stays were reproduced. This independent frozen-data check ran on Windows. Its private cell-level inputs and outputs are excluded from the distribution.
- Input validation, strict and stored weights, edgeless inputs, empty capped results and a persisted AnnData H5AD result are covered in the public regression suite.

中文核验：10 细胞和 HESC 的全部细胞归属、精确区间、评分及推荐均与 R 版一致。三种 Seurat 优化器在开启和关闭单例处理时共完成六组比对，含原始分群与逐分辨率查询；35 组选表用例全部通过。冻结的 1,000 细胞图再次得到 2,796 种划分、2,882 个区间及 2,535,415 次缩图继承。公开测试使用随包示例和合成数据，保留可复现性。

From the Python source directory after installation, run:

~~~sh
python -m unittest discover -s tests -v
~~~
