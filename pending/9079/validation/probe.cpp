// [[Rcpp::depends(BH)]]
// [[Rcpp::plugins(cpp17)]]
#include "seurat_path.cpp"

// [[Rcpp::export]]
Rcpp::IntegerMatrix fixed_points(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
    Rcpp::IntegerVector types, Rcpp::NumericVector values, Rcpp::NumericVector overlaps,
    Rcpp::CharacterVector points) {
    auto enc = mml_path_common::encode_weights(values, overlaps, 20);
    std::vector<mml_s55::Edge> edges;
    for(int e=0; e<i.size(); ++e) edges.push_back({i[e]-1,j[e]-1,enc.weights[types[e]-1]});
    std::sort(edges.begin(),edges.end(),[](const auto&a,const auto&b) {
        return std::tie(a.u,a.v)<std::tie(b.u,b.v);
    });
    mml_s55::Optimizer o(n,edges,enc.scale,1,1,10,10,0);
    Rcpp::IntegerMatrix out(n,points.size());
    for(int q=0; q<points.size(); ++q) {
        mml_s55::Trace t(mml_path_common::resolution(Rcpp::as<std::string>(points[q])),false);
        auto p=o.run(t);
        for(int u=0; u<n; ++u) out(u,q)=p[u]+1;
    }
    return out;
}
