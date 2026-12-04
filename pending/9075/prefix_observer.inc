struct FixedPrefixStop {};
struct FixedPrefixObserver {
    using clock=std::chrono::steady_clock;
    clock::time_point entry,graph,plan,first,last;
    static double seconds(clock::time_point x, clock::time_point y){return std::chrono::duration<double>(y-x).count();}
    int stop = 0;
    uint64_t visits = 0, prefix_visits = 0, leaves = 0, prefix_leaves = 0;
    std::vector<Labels> labels;
    std::vector<std::string> lo, hi;
    Labels lc, rc;
    void reset() {
        *this = {}; entry=clock::now();
        const char* limit = std::getenv("MML_PREFIX_LEAVES");
        if (limit) stop = std::atoi(limit);
    }
    void visit(bool in_prefix) {
        ++visits;
        if (in_prefix) ++prefix_visits;
    }
    void emit(const Labels& cells, const std::string& lower, const std::string& upper,
              bool left, bool right, bool in_prefix) {
        ++leaves;
        if (in_prefix) ++prefix_leaves;
        if (stop <= 0) return;
        labels.push_back(cells); lo.push_back(lower); hi.push_back(upper);
        lc.push_back(left); rc.push_back(right);
        if(leaves==1)first=clock::now();
        if (prefix_leaves == static_cast<uint64_t>(stop)) { last=clock::now(); throw FixedPrefixStop{}; }
    }
    Rcpp::List report(bool stopped) const {
        return Rcpp::List::create(Rcpp::_["early_stop"]=stopped,
            Rcpp::_["timing"]=Rcpp::List::create(Rcpp::_["graph_seconds"]=seconds(entry,graph),
            Rcpp::_["plan_seconds"]=seconds(graph,plan),Rcpp::_["first_leaf_seconds"]=seconds(plan,first),
            Rcpp::_["hot_seconds"]=seconds(first,last)),
            Rcpp::_["counts"]=Rcpp::List::create(Rcpp::_["visits"]=double(visits),
                Rcpp::_["p_visits"]=double(prefix_visits),Rcpp::_["leaves"]=double(leaves),
                Rcpp::_["p_leaves"]=double(prefix_leaves)),
            Rcpp::_["events"]=Rcpp::List::create(Rcpp::_["lo"]=lo,Rcpp::_["hi"]=hi,
                Rcpp::_["lc"]=lc,Rcpp::_["rc"]=rc,Rcpp::_["labels"]=labels));
    }
};
thread_local FixedPrefixObserver fixed_observer;