# MML Python 进度原型

[English](README.md)

此原型在 MML 9044 的 Simple 内核上增加每次调用独立的进度显示，报告已算完的初始分辨率区间数、局部分支末端数、耗时和阶段。各区间的计算量可能相差很大。四张结果表准备好后才显示完成。本原型沿用 9044 原有的存图方式。

构建需要系统已安装 Boost 头文件，以及支持 C++17、POSIX 线程和原生 128 位整数的 GCC。Windows 请使用 64 位 MinGW-w64 POSIX 工具链。将 g++ 放入 PATH，或用 CXX 指定编译器文件。Boost 位于非标准位置时，将 MML_BOOST_INCLUDE 指向包含 boost/ 的目录。进入当前目录，执行以下命令。本版验证平台为 Windows x64、Python 3.12。

```shell
python -m pip install -r requirements.txt
python rebuild.py
python example_progress.py
```

调用 `mml_progress.enumerate_encoded` 或 `mml_progress.enumerate_louvain` 时传入 `progress=True` 或回调函数。默认关闭进度显示。

十细胞示例验证全部 12 种划分的逐细胞归属矩阵和推荐分辨率 81/92。分辨率恰好等于 45/17 时有一个独立方案。

MML 开发者为王俊博、李国斌和廖建友。许可证见 COPYING（GPL-3）和 NOTICE-Boost（Boost Software License 1.0）。
