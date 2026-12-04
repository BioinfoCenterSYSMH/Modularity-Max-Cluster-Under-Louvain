RcppExport SEXP mml_reference_trace(SEXP input,SEXP p,SEXP side){BEGIN_RCPP
Rcpp::List g(input);Integer t=0;auto graph=build_graph(g["n"],g["i"],g["j"],g.containsElementNamed("type")?g["type"]:g["types"],g["values"],g["overlap"],g["k"],t);
auto r=resolution(Rcpp::as<std::string>(p));Prefix none;Trace x(r,Rcpp::as<bool>(side),none,t);AUD a;unsigned long long fee=~0ull;
for(int i=0;i<64;++i){auto u=auclock();auto v=auclock();fee=std::min(fee,v-u);}
ob70=&a;struct Reset{~Reset(){ob70=nullptr;}}reset;
auto y=run(graph,x);auto next=x.next();
return Rcpp::List::create(Rcpp::_["action"]=a.a,Rcpp::_["rounds"]=a.rounds,Rcpp::_["levels"]=a.levels,Rcpp::_["cost"]=a.cost,Rcpp::_["fee"]=(double)fee,Rcpp::_["next"]=next?next->str():"Inf",Rcpp::_["closed"]=x.end_closed,Rcpp::_["membership"]=y);
END_RCPP}
