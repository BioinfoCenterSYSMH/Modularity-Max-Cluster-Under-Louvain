#pragma once
// Value adapters for the small R-facing types used by the shared Simple C++ source.
#include "types.h"
#include <atomic>
#include <cstddef>
#include <cmath>
using R_xlen_t = std::ptrdiff_t;
inline const auto& NA_STRING = mmlio::missing_string;
inline constexpr int NA_INTEGER = mmlio::missing_int, NA_LOGICAL = NA_INTEGER, TRUE = 1;
inline constexpr double NA_REAL = mmlio::missing_real;
namespace Rcpp {
using IntegerVector = mmlio::Ints;
using LogicalVector = mmlio::Ints;
using NumericVector = mmlio::Reals;
using DataFrame = mmlio::Table;
using List = mmlio::Table;
inline constexpr auto _ = mmlio::fields;
struct CharacterVector : mmlio::Strings {
    using mmlio::Strings::vector;
    static bool is_na(const std::string& x){return x.empty();}
};
template<class T> T as(const std::string& s){return T(s);}
[[noreturn]] inline void stop(const char* m){mmlio::fail(m);}
inline thread_local const std::atomic<bool>* token=nullptr;
inline void checkUserInterrupt(){if(token && token->load(std::memory_order_relaxed))throw std::runtime_error("MML computation cancelled");}
}
template<class T>struct ArrayView {
    const T* data;
    std::size_t length;
    std::size_t size()const{return length;}
    const T& operator[](std::size_t i)const{return data[i];}
};
