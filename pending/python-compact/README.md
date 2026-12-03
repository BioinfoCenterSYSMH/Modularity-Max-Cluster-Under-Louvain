# MML Python compact adjacency candidate

[中文](README.zh-CN.md)

This candidate uses the MML 9044 Simple kernel with the compact adjacency layout. It stores each cell’s neighbors in order and shares exact edge weights. The Python entry point supports strict Jaccard and stored weights. The high-level cluster cap defaults to 101. Use `max_clusters=None` to retain every cluster count.

The source builds against a system installation of Boost headers with GCC in C++17 mode, POSIX threads and native 128-bit integers. On Windows use a 64-bit MinGW-w64 POSIX GCC toolchain. Make g++ available on PATH or set CXX to the compiler executable. If Boost is outside the compiler's include search path, set MML_BOOST_INCLUDE to the directory that contains boost/. Build and run the ten-cell example in this directory. The tested Python version is 3.12 on Windows x64.

```shell
python -m pip install -r requirements.txt
python rebuild.py
python example_ten.py
```

For optional independent rescoring, install Numba and use the helpers in `optional_scores/`. The normal result already includes the exact classical modularity.

The ten-cell test checks the membership matrix for all 12 partitions and the recommended resolution of 81/92. The exact resolution 45/17 has a partition confined to that point.

MML developers are Junbo Wang, Guobin Li and Jianyou Liao. For licensing, see COPYING (GPL-3) and NOTICE-Boost (Boost Software License 1.0).
