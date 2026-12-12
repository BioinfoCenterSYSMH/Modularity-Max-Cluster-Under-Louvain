# MML 0.3.1.9080 让 Seurat Louvain 从第一次改变选择的位置接着算

[English](README.md) · [Windows 安装包，适用于 R 4.6 x64](downloads/MML_0.3.1.9080.zip) · [R 源码包](downloads/MML_0.3.1.9080.tar.gz) · [多项式时间证明](POLYNOMIAL.zh-CN.md) · [加速正确性证明](PROOF.zh-CN.md) · [校验值](SHA256.json)

相邻分辨率下，前几千个细胞可能都做了相同的选择。9080 记录第一次可能改变选择的位置。到达交点时，如果该次启动进入时的随机数状态相同，就从那里继续。406 细胞的 PBMC3k 图使用 10 次随机启动、最多 101 群，双线程全域用时由 176.68 秒降至 85.64 秒。两版均得到 2,360 种合格分群、2,714 段区间，七项输出完全一致。

## 多次打乱顺序仍能完整枚举

固定近邻数的 Jaccard 图上，每次选群都相当于比较几条直线。随着分辨率提高，只有线与线相交时选择才可能改变。同一个区间里，只要前面的选择相同，下一次打乱顺序时的随机数状态也会相同。即使各次启动的分群不变，也要检查不同启动的得分线何时相交。最后归并只有一个细胞的群时，结果由原始标签和预设规则决定。

固定图、访问规则、种子和平局规则后，让分辨率成为唯一自由参数。对固定或有固定上限的近邻数、固定启动和迭代次数，精确参考算法的保守算术操作上界为 $O_k(n^{15})$，模块度设置 2 为 $O_k(n^{11})$。当正权边数随细胞数至多线性增长时，两者均可用 $O_k(n^8)$。证明还允许启动数和迭代上限按多项式增长，并相应计入这两项开销。这里给出数学证明。Simple 的 Lean 证明另有适用范围。

## 使用方法

以下示例假设已经安装依赖，工作目录中有 Windows 安装包，Seurat 对象 `obj` 里有一张用 20 个近邻构建的 Jaccard SNN 图。

```r
install.packages("MML_0.3.1.9080.zip", repos = NULL, type = "win.binary")
library(MML)
out <- EnumerateLouvain(
  obj, graph = "RNA_snn", k = 20L, weights = "jaccard",
  workers = 2L, split_points = "auto", r_max = Inf, max_clusters = 101L,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1L, modularity.fxn = 1L,
                        n.start = 10L, n.iter = 10L, random.seed = 0L,
                        group.singletons = TRUE, keep.raw = TRUE,
                        resolution = 0.8, accelerate = TRUE)
)
fit <- MMLResults(out)
fit$intervals
fit$queries
fit$settings$search_plan$reuse
```

`algorithm = 1L` 使用 Seurat Louvain，`2L` 另做多层细化。`modularity.fxn = 1L` 时 `r_max = Inf` 覆盖所有非负分辨率，设置 2 按 Seurat 的接口搜索至 1。`resolution = 0.8` 只增加一次结果查询。`max_clusters = Inf` 保留所有群数。`keep.raw = FALSE` 可沿用 9079 的精简输出。默认启用加速，设 `accelerate = FALSE` 可在同一包内切回 9079 搜索和分段规则。Simple 仍是整个包的默认引擎。

## 从 Simple 迁移的计算方法

| 方法 | 在 Seurat Louvain 中怎样保持原有选择 |
|---|---|
| 分叉延续 | 从第一处可能变化的访问开始，恢复扫描位置、连续留群次数、群编号和空群栈。跳过的层仍生成相同的随机排列。交点本身单独核对平局。 |
| 换群后的局部更新 | 为已确定胜出的群保存一个保守的领先量。邻居移动时扣除可能损失的部分，余量为正时省去整行选群，连续满足条件的访问可以一起跳过。 |
| 缩图继承 | 原图有序群编号逐项一致时复用缩图。新粗层从全单例开始，若能证明每条边都无法产生正分，则整层无需换群。 |
| 有理数计算 | 用整数上下界快速判断，无法判定时精确比较。交点按分数处理。紧凑图用 64 位计算群内边权总和，平方和及最终乘积保持任意精度。 |
| 并行分段 | 自动模式在低分辨率处增加切点，线程空闲后从队列领取下一区间。给出 `split_points = numeric()` 可只开一个初始区间。 |

本版保留 Seurat 特有的随机访问、单例处理及多启动比较。Simple 中按严格增益推导的群数截断、运行中拆分并移交分支、成对或多分支同时推进和磁盘断点接续仍限于 Simple。两种引擎的平局处理、随机数消耗及停止规则不同。Leiden 保持原路径。

## 同一输入与输出的实测

| 图 | 细胞数 | 分辨率 | 线程 | 9079 秒 | 9080 秒 | 加速比 | 分群数 / 区间数 |
|---|---:|---|---:|---:|---:|---:|---:|
| PBMC3k | 406 | [0, 1] | 1 | 6.645 | 2.410 | 2.76× | 11 / 12 |
| PBMC3k | 406 | [0, 5] | 1 | 95.825 | 68.655 | 1.40× | 1,023 / 1,263 |
| PBMC3k | 406 | [0, 5] | 2 | 71.20 | 38.16 | 1.87× | 1,023 / 1,263 |
| PBMC3k | 406 | [0, ∞) | 1 (CPU 22) | 238.77 | 167.37 | 1.43× | 2,360 / 2,714 |
| PBMC3k | 406 | [0, ∞) | 1 (CPU 12) | 123.48 | 97.17 | 1.27× | 2,360 / 2,714 |
| PBMC3k | 406 | [0, ∞) | 2 | 176.68 | 85.64 | 2.06× | 2,360 / 2,714 |
| Shekhar | 4,641 | [0, 0.02] | 1 | 15.035 | 2.150 | 6.99× | 2 / 2 |
| NormalFibro | 20,000 | [0, 0.0005] | 1 | 32.83 | 3.71 | 8.85× | 1 / 1 |

每组使用同一张图、同一组逻辑核、同一线程数和同一套输出。Windows x64，R 4.6.0，算法 1，模块度设置 1，严格 Jaccard，近邻数 20，种子 0，10 次启动，每次最多 10 次外层迭代，归并单例并保留原始分群。有限范围不限制群数，全域按最终群数最多 101 群筛选。单线程用一个区间，双线程使用各版自动切点。耗时包括公开枚举调用与读取结果，倍率为 9079 耗时除以 9080 耗时。每个有限范围单线程值取两次平均，其余每组每版一次。单线程全域的两行在不同逻辑核上分别测量。当时本机另有并行工作，计时会随负载变化。

两张大图的测试只覆盖起始短区间，分别只有 2 种和 1 种分群。2 万细胞这段共复用了 6,434,623 次前缀访问，另有 36,855,527 次访问通过留群判断跳过。`arc_reads` 只计选群时收集候选的邻接项。完整 406 细胞图的高分辨率部分收益较小。最初候选在两次单线程全域对照中都更慢，改用整数下界判断新粗层后，两次均有改善。[早期结果及受其他任务影响的计时](validation/development.json)与[最终计时、CPU 时间和内存记录](validation/timings.json)分别保留。

## 复核结果

[R 包检查](validation/00check.log)通过全部 13 项脚本。[正式 ZIP 对照](validation/zip-validation.json)覆盖 47 张合成图、364 组设置。其中 356 组另做双线程核验，8 组仅计算零点。核对原始分群、最终分群、区间、评分、推荐、查询和查询对应的逐细胞标签。前两组测试含 3,372 次精确端点归属检查和 182 个内部单点区间，按设置计数。另用[独立整数计算](validation/certificates.json)检查 100,000 组粗层比较及 85,356 次邻居换群。

在 406 细胞图上，0.1 到 5 每隔 0.1 取一个点，[50 个点](validation/native.tsv)均与 Seurat 5.5.0 的分群一致，比较时统一群编号。原生 Seurat 使用双精度，接近平局时仍可能和精确算法分开，见 [9078 的类器官案例](../9078/README.zh-CN.md)。

在本目录的工作副本中，用两个独立 R 库分别安装 9079 和 9080。以下命令按 POSIX shell 编写，`LIB9079` 和 `LIB9080` 分别指向安装目录。合成图由脚本生成。实测图另行保存，[计时脚本](validation/measure.R)从环境变量读取冻结图。[构建记录](validation/build-verification.json)可核对安装包及动态库。

```sh
python validation/certificates.py
MML_TEST_LIB="$LIB9079" Rscript --vanilla validation/seurat-parity.R baseline
MML_TEST_LIB="$LIB9080" Rscript --vanilla validation/seurat-parity.R candidate
MML_TEST_SUITE=cache MML_TEST_LIB="$LIB9079" Rscript --vanilla validation/seurat-parity.R baseline
MML_TEST_SUITE=cache MML_TEST_LIB="$LIB9080" Rscript --vanilla validation/seurat-parity.R candidate
MML_TEST_LIB="$LIB9079" Rscript --vanilla validation/seurat-hierarchy.R baseline
MML_TEST_LIB="$LIB9080" Rscript --vanilla validation/seurat-hierarchy.R candidate
```
