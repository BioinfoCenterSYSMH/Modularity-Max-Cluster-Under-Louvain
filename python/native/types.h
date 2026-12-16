#pragma once
#include <algorithm>
#include <any>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mmlio {
using Ints = std::vector<int>;
using Reals = std::vector<double>;
using Strings = std::vector<std::string>;
using Sampler = std::function<int(int)>;
constexpr int missing_int = std::numeric_limits<int>::min();
constexpr double missing_real = std::numeric_limits<double>::quiet_NaN();
inline const std::string missing_string{};
[[noreturn]] inline void fail(const std::string& message) { throw std::invalid_argument(message); }
// The caller owns the native child process and cancels it on KeyboardInterrupt.
inline void poll() noexcept {}

struct Matrix {
    std::size_t rows, cols;
    std::shared_ptr<Ints> data;
    Matrix(std::size_t r, std::size_t c) : rows(r), cols(c) {
        if (r && c > Ints{}.max_size() / r) throw std::length_error("Membership matrix is too large.");
        data = std::make_shared<Ints>(r*c);
    }
    std::size_t ncol() const { return cols; }
    int& operator()(std::size_t r, std::size_t c) { return (*data)[r+c*rows]; }
    auto begin() { return data->begin(); }
    auto end() { return data->end(); }
};

struct Field {
    std::string name;
    template<class T> std::pair<std::string, std::any> operator=(const T& value) const {
        return {name, std::any(value)};
    }
};
struct FieldNames { Field operator[](const char* name) const { return {name}; } };
inline constexpr FieldNames fields{};

struct Table : std::map<std::string,std::any> {
    template<class... Fields> static Table create(Fields&&... entries) {
        Table table;
        (table.insert(std::forward<Fields>(entries)), ...);
        return table;
    }
    template<class T> const T& get(const std::string& key) const {
        return std::any_cast<const T&>(at(key));
    }
};
} // namespace mmlio
