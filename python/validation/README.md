# Windows preview validation · Windows 预览验证

Run `python -m unittest discover -s tests -v` against the installed wheel. The ten-cell and 498-cell HESC fixtures check every membership, exact interval, classical modularity and recommendation against frozen R outputs. The planner is checked against an independent R Beta 13 run, including the exact cuts, threshold samples and counts in each initial interval. Additional tests cover manual and single-root scheduling, all three Seurat engines, weight projection and AnnData persistence. The R and adapted native file hashes are listed in `kernel-sources.tsv`.

安装 wheel 后运行 `python -m unittest discover -s tests -v`。10 细胞与 498 细胞 HESC 示例向冻结的 R 结果核对每种分群的归属、精确端点、经典模块度和推荐结果。预分配单独核对 R Beta 13 生成的分割点、抽取的阈值数以及各初始区间的事件数。其余测试覆盖手动分割、从一个区间启动、Seurat 的三种优化器、权重投影与 AnnData 写盘重读。R 核心和 Python 适配文件的哈希值记录在 `kernel-sources.tsv`。
