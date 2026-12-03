# MML Python progress prototype

[中文](README.zh-CN.md)

This prototype adds per-call progress to the MML 9044 Simple kernel. It reports finished initial resolution intervals, local decision leaves, elapsed time and the current stage. The workload varies among intervals. The final completion event means that all four result tables are ready. This prototype uses the original 9044 graph storage.

The source builds against a system installation of Boost headers with GCC in C++17 mode, POSIX threads and native 128-bit integers. On Windows use a 64-bit MinGW-w64 POSIX GCC toolchain. Make g++ available on PATH or set CXX to the compiler executable. If Boost is outside the compiler's include search path, set MML_BOOST_INCLUDE to the directory that contains boost/. Build and run the ten-cell example in this directory. The tested Python version is 3.12 on Windows x64.

```shell
python -m pip install -r requirements.txt
python rebuild.py
python example_progress.py
```

Pass `progress=True` or a callback to `mml_progress.enumerate_encoded` or `mml_progress.enumerate_louvain`. Progress is disabled by default.

The ten-cell test checks the membership matrix for all 12 partitions and the recommended resolution of 81/92. The exact resolution 45/17 has a partition confined to that point.

MML developers are Junbo Wang, Guobin Li and Jianyou Liao. For licensing, see COPYING (GPL-3) and NOTICE-Boost (Boost Software License 1.0).
