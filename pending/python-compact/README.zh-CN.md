# MML Python 紧凑存图候选

[English](README.md)

此候选在 MML 9044 的 Simple 内核上采用紧凑存图，让单个细胞的邻居按访问顺序连续存储，并共享精确边权。Python 入口支持严格 Jaccard 和 stored 权重，高层调用默认保留至多 101 群的方案。需要保留全部群数时使用 `max_clusters=None`。

构建需要系统已安装 Boost 头文件，以及支持 C++17、POSIX 线程和原生 128 位整数的 GCC。Windows 请使用 64 位 MinGW-w64 POSIX 工具链。将 g++ 放入 PATH，或用 CXX 指定编译器文件。Boost 位于非标准位置时，将 MML_BOOST_INCLUDE 指向包含 boost/ 的目录。进入当前目录，执行以下命令。本版验证平台为 Windows x64、Python 3.12。

```shell
python -m pip install -r requirements.txt
python rebuild.py
python example_ten.py
```

原生输出已经含精确经典模块度。若要单独复核，可额外安装 Numba，使用 `optional_scores/` 下的工具。

十细胞示例验证全部 12 种划分的逐细胞归属矩阵和推荐分辨率 81/92。分辨率恰好等于 45/17 时有一个独立方案。

MML 开发者为王俊博、李国斌和廖建友。许可证见 COPYING（GPL-3）和 NOTICE-Boost（Boost Software License 1.0）。
