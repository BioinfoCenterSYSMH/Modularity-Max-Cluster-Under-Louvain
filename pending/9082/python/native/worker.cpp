// Python's private worker. The numerical kernels are shared with MML Beta 13.
#include "api.h"
#include "worker_limit.h"
#include <boost/json/src.hpp>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iterator>
#include <numeric>
#include <set>

namespace js = boost::json;

template<class T> std::vector<T> read_array(const char* name) {
    std::ifstream in(name, std::ios::binary|std::ios::ate);
    if (!in) throw std::runtime_error(std::string("Cannot open ")+name);
    const auto bytes = static_cast<std::streamoff>(in.tellg());
    if (bytes < 0 || bytes % sizeof(T)) throw std::runtime_error("Invalid binary array length");
    std::vector<T> data(static_cast<std::size_t>(bytes)/sizeof(T));
    in.seekg(0);
    if (bytes && !in.read(reinterpret_cast<char*>(data.data()), bytes)) throw std::runtime_error("Incomplete input array");
    return data;
}

js::object output(const Table& table, const std::string& prefix) {
    js::object result;
    for (const auto& [key, field] : table) {
        auto& v = result[key];
        if (field.type() == typeid(Matrix)) {
            const auto& m = std::any_cast<const Matrix&>(field);
            std::string name = prefix + "_" + key + ".bin";
            std::ofstream out(name, std::ios::binary);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out.write(reinterpret_cast<const char*>(m.data->data()), m.data->size()*sizeof(int));
            out.close();
            v = js::object{{"file",name},{"rows",m.rows},{"cols",m.cols}};
        } else if (field.type() == typeid(Table)) {
            v = output(std::any_cast<const Table&>(field),prefix+"_"+key);
        } else if (field.type() == typeid(Ints)) {
            js::array list;
            for (int i:std::any_cast<const Ints&>(field)) {
                if (i == mmlio::missing_int) list.push_back(nullptr); else list.emplace_back(i);
            }
            v = std::move(list);
        } else if (field.type() == typeid(Reals)) {
            js::array list;
            for (double x:std::any_cast<const Reals&>(field)) {
                if (std::isfinite(x)) list.emplace_back(x); else list.push_back(nullptr);
            }
            v = std::move(list);
        } else if (field.type() == typeid(Strings)) {
            js::array list;
            for (const auto& s:std::any_cast<const Strings&>(field)) {
                if (s.empty()) list.push_back(nullptr); else list.emplace_back(s);
            }
            v = std::move(list);
        } else if (field.type() == typeid(std::string)) v = std::any_cast<const std::string&>(field);
        else if (field.type() == typeid(const char*)) v = std::any_cast<const char*>(field);
        else if (field.type() == typeid(bool)) v = std::any_cast<bool>(field);
        else if (field.type() == typeid(int)) v = std::any_cast<int>(field);
        else if (field.type() == typeid(double)) v = std::any_cast<double>(field);
        else throw std::logic_error("Unknown output field "+key);
    }
    return result;
}

// R's fixed set.seed(1), Mersenne-Twister, sample.kind="Rejection".
// The optimizer memoizes the first draw for each tie size.
int singleton_recipient(int count) {
    std::array<std::uint32_t,624> state;
    std::uint32_t seed=1;
    for (int i=0;i<51;++i) seed=69069u*seed+1;
    for (auto& s:state) { seed=69069u*seed+1; s=seed; }
    std::size_t index=624;
    auto next=[&]() {
        if (index==624) {
            for (int i=0;i<624;++i) {
                auto y=(state[i]&0x80000000u)|(state[(i+1)%624]&0x7fffffffu);
                state[i]=state[(i+397)%624]^(y>>1)^((y&1u)?0x9908b0dfu:0u);
            }
            index=0;
        }
        auto y=state[index++];
        y^=y>>11; y^=(y<<7)&0x9d2c5680u; y^=(y<<15)&0xefc60000u; return y^(y>>18);
    };
    int bits=0;
    while ((std::uint64_t(1)<<bits)<static_cast<unsigned>(count)) ++bits;
    std::uint64_t value;
    do {
        value=0;
        for (int used=0;used<=bits;used+=16) value=(value<<16)|(next()>>16);
        value &= (std::uint64_t(1)<<bits)-1;
    } while (value>=static_cast<unsigned>(count));
    return static_cast<int>(value)+1;
}

int canonical_k(const Reals& sorted,int limit) {
    if (sorted.empty()) return 1;
    if (sorted.back()>1 || sorted.size()>static_cast<std::size_t>(limit)) return 0;
    auto fits=[](double w,int k) {
        const double t=std::nearbyint((2.0*k)*w/(1+w));
        return t>=1 && t/(2.0*k-t)==w;
    };
    double probe=sorted.front();
    for (long long candidate=1;candidate<=limit;++candidate) {
        int k=static_cast<int>(candidate);
        if (!fits(probe,k)) continue;
        auto miss=std::find_if(sorted.begin(),sorted.end(),[&](double w){return !fits(w,k);});
        if (miss==sorted.end()) return k;
        probe=*miss;
    }
    return 0;
}

struct Encoding {
    int k;
    Reals overlap, values;
    std::string selection;
    double scale;
};

Encoding encode(const Reals& w,const std::string& mode,int k,int n) {
    if (mode=="stored") return {0,{},w,"stored",1};
    double scale = w.empty()?1:std::max(1.,w.back());
    if (mode=="jaccard") {
        if (!k) k=canonical_k(w,n);
        if (!k || scale!=1) throw std::invalid_argument("Input does not match a Jaccard table.");
        Reals t;
        for (double x:w) {
            const double a=std::nearbyint((2.0*k)*x/(1+x));
            if (a<1 || a/(2.0*k-a)!=x) throw std::invalid_argument("Input does not match the specified Jaccard table.");
            t.push_back(a);
        }
        return {k,t,w,"jaccard",1};
    }
    if (mode!="auto") throw std::invalid_argument("Unknown weight mode.");
    std::string method="supplied";
    if (!k) {
        k=scale==1 ? canonical_k(w,65536) : scaled_exact_k_cpp(w,scale,65536);
        method="exact_match";
        if (k<=0) { k=minimax_jaccard_cpp(w,scale,128); method="minimax"; }
    }
    auto codes=nearest_jaccard_cpp(w,scale,k);
    Reals t(codes.begin(),codes.end()), projected;
    for (double a:t) projected.push_back(a/(2.0*k-a));
    return {k,std::move(t),std::move(projected),method,scale};
}

js::object evaluate(const js::object& c) {
    const auto integer=[&](const char* key){return js::value_to<int>(c.at(key));};
    const auto text=[&](const char* key){return js::value_to<std::string>(c.at(key));};
    const int n=integer("n"), workers=integer("workers"),cap=integer("cap"), k=integer("k");
    auto i=read_array<int>("i.bin"), j=read_array<int>("j.bin"), types=read_array<int>("type.bin");
    auto w=read_array<double>("weight.bin");
    if (n<1 || workers<1 || cap<0 || k<0 || i.size()!=j.size() || i.size()!=types.size())
        throw std::invalid_argument("Malformed graph dimensions or controls.");
    for (std::size_t e=0;e<i.size();++e)
        if (i[e]<1 || j[e]>n || i[e]>=j[e] || types[e]<1 || static_cast<std::size_t>(types[e])>w.size())
            throw std::invalid_argument("Invalid edge index.");
    for (double x:w) if (!(x>0) || !std::isfinite(x)) throw std::invalid_argument("Invalid graph weight.");
    if (!std::is_sorted(w.begin(),w.end())) throw std::invalid_argument("Weight dictionary must be sorted.");
    auto weights=encode(w,text("weights"),k,n);
    const auto engine=text("engine");
    auto points=js::value_to<Strings>(c.at("splits"));
    const bool automatic=points.size()==1 && points.front()=="auto";
    if (automatic) points=engine=="seurat" ? Strings{"1/2","1","2"} : Strings{};
    const auto requested=resolution_ranges_cpp(points,text("r_max"));
    auto limit=requested.get<std::string>("r_max");
    auto splits=requested.get<Strings>("split_points");
    Table path;
    if (engine=="simple") {
        path=enumerate_capped_parallel_cpp(n,i,j,types,weights.values,weights.overlap,weights.k,
            automatic ? Strings{"auto"} : splits,limit,workers,cap,
            c.contains("task")?text("task"):"full",c.contains("lower")?text("lower"):"0",
            !c.contains("closed")||c.at("closed").as_bool(),c.contains("parts")?integer("parts"):1);
        if (automatic) splits=path.get<Table>("search_plan").get<Strings>("scan_split_points");
    } else if (engine=="seurat") {
        const int algorithm=integer("algorithm"), fxn=integer("fxn");
        const int iter=integer("iterations"), seed=integer("seed");
        if (algorithm!=4 && fxn==2 && !resolution_ranges_cpp({"1"},limit).get<Strings>("split_points").empty()) {
            limit="1";
            splits=resolution_ranges_cpp(splits,limit).get<Strings>("split_points");
        }
        Table raw;
        if (algorithm==4) {
            raw=leiden_path_cpp(n,i,j,read_array<int>("diagonal.bin"),splits,limit,workers,iter,
                std::max(1,seed),read_array<int>("initial.bin"),read_array<int>("sizes.bin"));
        } else {
            raw=seurat_path_cpp(n,i,j,types,weights.values,weights.overlap,weights.k,splits,limit,
                               workers,algorithm,fxn,integer("starts"),iter,seed);
        }
        auto points=js::value_to<Strings>(c.at("queries"));
        path=seurat_results_cpp(n,i,j,types,weights.values,weights.overlap,weights.k,
            raw.get<Matrix>("membership"),raw.get<Table>("intervals"),c.at("group").as_bool(),cap,
            points,requested.get<std::string>("r_max"),algorithm==4?1:fxn,singleton_recipient);
        path["search_plan"]=raw.at("search_plan");
        raw.erase("search_plan");
        path["raw"]=std::move(raw);
    } else throw std::invalid_argument("Unknown engine.");
    auto obj=output(path,"path");
    obj["k"]=weights.k; obj["scale"]=weights.scale; obj["selection"]=weights.selection;
    obj["projected"]=js::value_from(weights.values);
    obj["requested"]=requested.get<std::string>("r_max");
    obj["limit"]=limit; obj["splits"]=js::value_from(splits);
    return obj;
}

int main() {
    static_assert(sizeof(int)==4 && sizeof(double)==8);
    try {
        std::ifstream config("request.json",std::ios::binary);
        std::string text{std::istreambuf_iterator<char>(config),{}};
        auto config_json=js::parse(text);
        const auto& c=config_json.as_object();
        auto guard = set_worker_limit(c.contains("worker_bytes") ? js::value_to<std::uint64_t>(c.at("worker_bytes")) : 0);
        auto result=evaluate(c);
        result["worker_guard"]=guard;
        std::ofstream out("result.json",std::ios::binary);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<js::serialize(result);
        out.close();
        return 0;
    } catch (const std::bad_alloc&) { std::cerr<<"MML worker allocation failed\n"; return 72; }
      catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
