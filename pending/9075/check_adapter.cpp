#include <algorithm>
#include <atomic>
#include <chrono>
#include <string>
#include <vector>
#include <numeric>
#include <iostream>
#include <cstdlib>
#include <boost/multiprecision/cpp_int.hpp>
using Integer=boost::multiprecision::cpp_int;
using Labels=std::vector<int>;
struct Bound{Integer num,den;};struct BranchRange{Bound* lo;Bound* hi;};
template<class W>struct BranchLevel{std::vector<W> degree;std::vector<std::vector<W>> a;
 template<class F>void raw_edges(int i,int,F f)const{for(int j=0;j<(int)a.size();j++)if(a[i][j])f(j,a[i][j]);}};
#include "MML/src/tiny_projection.h"
#include "MML/src/terminal_cut.h"
int main(){int n;Bound a,b;while(std::cin>>n>>a.num>>a.den>>b.num>>b.den){
 BranchLevel<long long> g;g.degree.resize(n);for(auto& x:g.degree)std::cin>>x;
 g.a.assign(n,std::vector<long long>(n));for(auto& r:g.a)for(auto& x:r)std::cin>>x;
 Labels p(n);std::iota(p.begin(),p.end(),0);bool ok=terminal_cut::certify(g,{&a,&b},p);
 std::cout<<ok;for(auto x:p)std::cout<<" "<<x;std::cout<<"\n";}}
