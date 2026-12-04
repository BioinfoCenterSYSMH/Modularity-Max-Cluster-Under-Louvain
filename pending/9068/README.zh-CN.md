# MML 0.3.1.9068 独立开关版

[English](README.md) · **简体中文**

本研究版为 [9066 实验算法](../9066/README.zh-CN.md)增加独立开关。稳定基线仍为 9062，Simple 搜索的默认行为保持原样。这次接口改动没有单独计算新的加速倍数。

```r
Sys.setenv(MML_CERT_BLOCKS="1", MML_CERT_EXTERNAL_BOUND="1", MML_CERT_CONFLICT_MERGE="1")
# 此处运行常用的 Simple 引擎调用。
Sys.unsetenv(c("MML_CERT_BLOCKS","MML_CERT_EXTERNAL_BOUND","MML_CERT_CONFLICT_MERGE"))
```

- 总开关默认关闭，此时运行原有 9062 搜索，忽略两个子开关。
- 总开关开启后，两个子开关默认均为 1。第一个允许在粗略得分上界不足时，逐个比较外部邻点。第二个允许合并有疑问的两个块，再次验证。
- 两个子开关均关闭时只尝试初版保守证书。只开合并时，程序可以保守地选择邻接块合并；只开精细比较时，无法确认选群则直接回退。

所有设置在含负分赢家、真实跨块移动及五个内点闭单点的测试中均复现基线四表。1,000 细胞的单线程和十线程均复现冻结全路径。两个开关全开，Özel 的 [50000,128000] 仍与 9066 的 64 种划分和 64 段区间逐项相等。[证明与完整输出计时](../9066/README.zh-CN.md) · [独立参考核验](../9066/independent-verification.zh-CN.md)。

### 安装

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9068/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9068")
```

### 最终安装检验

最终 9068 源包的 SHA-256 为 `db800f602cd5904fd6de17325b803bfb52941542145b3025bda92014bfcc2307`。在 Windows R 4.6.0 中，默认环境及启用实验算法分别运行 `R CMD check --no-manual --no-build-vignettes`，两次均返回 OK。初次启用新算法时，一项旧加速器测试要求旧路径的内部计数为正。最终包将两项旧加速器测试放回各自对应的环境，保留原有断言，并为新开关及回退增加独立测试。生产代码和公开示例数据保持原样。重新安装 Windows 包（SHA-256 为 `89551aeb1ab8798ec7df54038a9391600ac448c0568c063468f723fa210b1af7`）后，单线程和十线程均复现 1,000 细胞全域结果，并重现 Özel 宽窗的 64 种划分。

[给定两处分辨率时的决策复用原型](research/fixed-r/README.zh-CN.md)另行提供，附合成例子。可安装包保留上文的连续枚举算法。
