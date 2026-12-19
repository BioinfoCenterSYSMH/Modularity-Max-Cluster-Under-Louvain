#pragma once
#include "types.h"
using mmlio::Ints;
using mmlio::Reals;
using mmlio::Strings;
using mmlio::Table;
using mmlio::Matrix;
Ints nearest_jaccard_cpp(Reals, double, int);
int scaled_exact_k_cpp(Reals, double, int);
int minimax_jaccard_cpp(Reals, double, int);
Table resolution_ranges_cpp(Strings, std::string);
Table enumerate_capped_parallel_cpp(int, Ints, Ints, Ints, Reals, Reals, int, Strings, std::string, int, int,
                                    std::string, std::string, bool, int);
Table seurat_path_cpp(int, Ints, Ints, Ints, Reals, Reals, int, Strings, std::string, int, int, int, int, int, int);
Table leiden_path_cpp(int, Ints, Ints, Ints, Strings, std::string, int, int, int, Ints, Ints);
Table seurat_results_cpp(int, Ints, Ints, Ints, Reals, Reals, int, Matrix, Table, bool, int, Strings, std::string, int, mmlio::Sampler);
