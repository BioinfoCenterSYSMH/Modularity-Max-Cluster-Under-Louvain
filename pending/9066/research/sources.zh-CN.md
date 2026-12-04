# 可复用的研究依据

2026-12-04 核对论文全文、出版记录或原项目。下面区分原作者给出的结论与我们在 MML 中检验的用途。查找词包括 parametric greedy crossing, dynamic Louvain frontier, exact state merging, change propagation, persistence, minimum spanning trees and single linkage。没有把这些检索当作全面的新颖性审查。

1. Gupta 与 Roughgarden 的 [A PAC Approach to Application-Specific Algorithm Selection](https://theory.stanford.edu/~tim/papers/features.pdf)，[期刊 DOI](https://doi.org/10.1137/15M1050276)。第 3.2 节用比较函数的交叉次数及可遇到的属性取值数控制参数空间复杂度，定理 3.6 的对象是伪维数。我们沿用“决策比较保持，路径就保持”的论证。这里还必须单独处理零分平局、右极限、跨层缩图和块外竞争。
2. Gower 与 Ross 的 [Minimum Spanning Trees and Single Linkage Cluster Analysis](https://academic.oup.com/jrsssc/article/18/1/54/6882518) 说明生成树保留单链接层次的信息。[Kruskal 原文](https://www.cs.yale.edu/homes/lans/readings/routing/kruskal-1956.pdf)提供排序并合并分量的构造。对此处的相似度改用降序最大生成森林，独立核验每条原始边两端树路径的最小阈值。该定理给出辅助图的连通性，Louvain 分离还需要逐步比分。
3. Acar、Ahmed 与 Blume 的 [Imperative Self-Adjusting Computation](https://doi.org/10.1145/1328438.1328476) 研究命令式程序中的依赖跟踪与变更传播，并证明其语言模型下与从头求值的一致性。MML 可记录读入的归属、体量及参数比较，并在相应条件依旧成立时复用后续运算。移植要计入记录依赖的成本，需要覆盖非邻接候选变化与缩图编号。
4. Kuznetsov 等的 [Efficient State Merging in Symbolic Execution](https://www.cs.rhul.ac.uk/home/uaac003/papers/pldi12.pdf)，[DOI](https://doi.org/10.1145/2254064.2254088)。论文提出按后续查询成本选择合并位置。本研究在缓存前统计有序状态重合率，再扩展已完成路径的精确有效区间。相同群数与相同 Q 只可帮助查找，独立核验须比较真正控制未来的状态。
5. Driscoll 等的 [Making Data Structures Persistent](https://www.cs.cmu.edu/~sleator/papers/Persistence.htm)，[DOI](https://doi.org/10.1016/0022-0000(89)90034-2)，讨论保留历史版本并结构共享的条件。[immer](https://github.com/arximboldi/immer) 提供 C++ 持久化容器。我们先数 4 KiB 页在复制后实际写入的比例。密集写入时需要把复制成本和间接寻址一并计算，论文中的界不能直接套在 MML 的大型稠密数组上。
6. Sahu 的 [DF Louvain](https://arxiv.org/abs/2404.19634) 在动态图发生边的更改后筛选相关节点、增量扩大处理范围。[全文的算法](https://arxiv.org/html/2404.19634v1)启发了对精确邻域失效范围的诊断。MML 固定原图，变化量是 r；社区体量变化也会改变分数。直接采用原文的启发式节点筛选无法推出 MML 返回同一条确定性轨迹。
7. Traag、Waltman 与 van Eck 的 [From Louvain to Leiden](https://doi.org/10.1038/s41598-019-41695-z) 展示 Louvain 的连通性问题及 Leiden 的细化保证。该结果说明需要区分优化器本身与最后的连通性质。这里的真实反例检验的是指定的 Simple Louvain 与按剩余分数阈值构造的辅助图，两者联合形成一个不同的命题。
8. [CRoaring](https://github.com/RoaringBitmap/CRoaring) 的压缩位图适合存储变动的细胞索引。研究原型先比较稀疏索引对与稠密快照的实际字节数，只依赖 base R，暂未引入第三方运行依赖。高变动率时自动保存整列，低变动率时才存差分。
9. [Amdahl 1967](https://doi.org/10.1145/1465482.1465560) 提醒我们把仍需执行的工作算进去。用 p 表示可优化工作的占比、s 表示该部分的加速倍数，固定工作量的模型给出 1/((1−p)+p/s)。使用已归属的 CPU 样本作判断时，要另行验证线程调度、实际墙钟、阶段重叠和全域后期的工作构成。
