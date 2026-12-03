    if (total > 0 && count != 0) {
        Integer den = total * total;
        Integer maximum = *std::max_element(path.numerators.begin(), path.numerators.end());
        for (std::size_t idx = 0; idx < count; ++idx) {
            Rational q(path.numerators[idx], den);
            exact[idx] = q.str();
            modularity[idx] = q.convert_to<double>();
            is_best[idx] = path.numerators[idx] == maximum;
        }
    }
