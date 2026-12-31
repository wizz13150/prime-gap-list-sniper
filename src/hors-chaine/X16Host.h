#pragma once
#include "X16Record.h"
#include <set>
#include <csignal>
#include <memory>
namespace x16 {
inline volatile std::sig_atomic_t interrupted=0;
inline void stop(int){interrupted=1;}
struct Options {
    U head=256,active=8192;bool deep10=false,alt=false;
    U shift=0,rows=16384,ppm=83334,depth=1000000000,workers=4,rescue=2,wave=6,batch=32768,divisor=12;
    L start=0,plans=1;
    double target=42.7342,report=22.,growth=1.15;
    U prefilter=1,prp_tpi=0,prp_grid=0,dense=0,kernel26=1,spin26=0,flights27=1,burst27=1,fill27=1,priority28=0,drain28=0,lead28=0,focus29=0,confirm29=0;
    U check_depth30=1000000;
    bool async30=false;
    bool native_small=false,pipeline=false;
    bool audit=true,raw=false,wings=true,fast=false;
    std::string file,prefix,output;
    void parse(int argc,char** argv){
        std::set<std::string> seen;
        for(int i=1;i<argc;i+=2){
            const std::string key=argv[i];
            require(i+1<argc&&seen.insert(key).second,"missing value or duplicate option");
            const std::string v=argv[i+1];
            auto u=[&](U lo,U hi){return U(integer(v,lo,hi));};
            if(key=="--shift")shift=u(256,16383);
            else if(key=="--pipeline")pipeline=u(0,1)!=0;
            else if(key=="--native-small")native_small=u(0,1)!=0;
            else if(key=="--prp-grid")prp_grid=u(0,32768);
            else if(key=="--prp-tpi")prp_tpi=u(0,32);
            else if(key=="--dense")dense=u(0,3);
            else if(key=="--async-checks")async30=u(0,1)!=0;
            else if(key=="--check-depth")check_depth30=u(1000000,1000000000);
            else if(key=="--focus")focus29=u(0,9);
            else if(key=="--check-threads")confirm29=u(0,64);
            else if(key=="--lead")lead28=u(0,1048576);
            else if(key=="--priority")priority28=u(0,250);
            else if(key=="--drain")drain28=u(0,2);
            else if(key=="--burst")burst27=u(1,64);
            else if(key=="--fill")fill27=u(1,64);
            else if(key=="--flights")flights27=u(1,2);
            else if(key=="--kernel")kernel26=u(1,4);
            else if(key=="--prp-wait")spin26=u(0,1);
            else if(key=="--head")head=u(1,256);
            else if(key=="--active")active=u(0,262144);
            else if(key=="--deep10")deep10=u(0,1)!=0;
            else if(key=="--alt")alt=u(0,1)!=0;
            else if(key=="--crt")file=v;
            else if(key=="--prefix")prefix=v;
            else if(key=="--output")output=v;
            else if(key=="--start")start=integer(v,0,UINT64_MAX);
            else if(key=="--plans")plans=integer(v,1,UINT64_MAX);
            else if(key=="--rows")rows=u(1,1048576);
            else if(key=="--depth"){depth=u(100000,1000000000);count_primes(depth);}
            else if(key=="--select"){divisor=u(1,512);ppm=(1000000+divisor-1)/divisor;}
            else if(key=="--ppm"){divisor=0;ppm=u(1953,1000000);}
            else if(key=="--workers")workers=u(1,64);
            else if(key=="--rescue")rescue=u(1,100);
            else if(key=="--prefilter")prefilter=u(1,32);
            else if(key=="--growth"){
                size_t used=0;growth=std::stod(v,&used);
                require(used==v.size()&&std::isfinite(growth)&&growth>=1.&&growth<=1.5,"growth");
            }
            else if(key=="--wave")wave=u(1,32768);
            else if(key=="--batch")batch=u(1,32768);
            else if(key=="--fast")fast=u(0,1)!=0;
            else if(key=="--audit")audit=u(0,1)!=0;
            else if(key=="--wings")wings=u(0,1)!=0;
            else if(key=="--rank"){require(v=="count"||v=="value","rank: count or value");raw=v=="count";}
            else if(key=="--target"||key=="--report"){
                size_t used=0;const auto d=std::stod(v,&used);
                require(used==v.size()&&std::isfinite(d)&&d>=0&&d<=1000,"bad merit");
                if(key=="--target")target=d;else report=d;
            }else throw std::invalid_argument("unknown option "+key);
        }
        require(!seen.count("--ppm")||!seen.count("--select"),"choose a single admission rule");
        require(shift&&!file.empty()&&!prefix.empty()&&!output.empty()&&wave<=batch&&target>=1.&&report<=target,"required parameters or inconsistent settings");
        require(!pipeline||(active&&wave==1&&growth==1.),"pipeline needs active rows, wave=1, growth=1");
        require(pipeline||(burst27==1&&fill27==1&&flights27==1),"burst/fill/dual require --pipeline");
        require(flights27<2||active>=2*batch,"dual requires at least two active batches");
        require(pipeline||(!priority28&&!drain28),"priority/drain require pipeline");
        require(!async30||(pipeline&&fast&&report>0),"async checks require fast pipeline and report >0");
        require(async30||check_depth30==1000000u,"check depth requires async checks");
        require(!focus29||(pipeline&&priority28&&flights27==1&&fill27==1&&focus29>=2&&prp_grid==batch),"focus needs one grid, priority and a single flight");
        if(kernel26==4){require(!prp_tpi||prp_tpi==4,"kernel 4 needs fallback TPI 4");prp_tpi=4;}
        require(!priority28||burst27==1,"choose priority or burst");
        require(!prp_grid||(prp_grid>=256&&prp_grid<=batch&&!(prp_grid&(prp_grid-1))),"grid must be a power of two within batch");
        require(plans<=UINT64_MAX/rows,"total count overflow");
        require(plans-1<=(UINT64_MAX-start)/rows,"plan range overflow");
    }
};
inline uint8_t oracle(const mpz_class& v){
    mpz_class x,e=(v-1)>>1,base=2;
    mpz_powm(x.get_mpz_t(),base.get_mpz_t(),e.get_mpz_t(),v.get_mpz_t());
    const U u=U(mpz_fdiv_ui(v.get_mpz_t(),8));
    return uint8_t(u==1||u==7?x==1:x==v-1);
}
inline std::vector<U> table(const Geometry& g,U depth){
    const U n=count_primes(depth);
    auto p=astra_prime_table(n+1u);
    require(g.k<n&&p[n-1]<=depth&&p[n]>depth,"bad prime table");
    p.pop_back();return p;
}
// Audit from unreduced numbers. No device axes, prepared residues or LUT.
inline std::vector<U> oracle_row(const Geometry& g,const std::vector<U>& primes,L index){
    const mpz_class origin=g.row(index)+g.parity;
    std::vector<uint8_t> composite(g.width,0);
    for(auto p:primes){
        U a=U(mpz_fdiv_ui(origin.get_mpz_t(),p));
        for(L j=a?p-a:0;j<g.width;j+=p)composite[size_t(j)]=1;
    }
    std::vector<U> live;
    for(U i=0;i<g.width;i++)if(!composite[i])live.push_back(i);
    return live;
}
inline void audit_row(const Geometry& g,const std::vector<U>& primes,L index,const U* bitmap){
    require(g.survivors(bitmap)==oracle_row(g,primes,index),"independent full-depth sieve audit failed");
}
inline x16rings::Config settings(const Options& o){
    x16rings::Config c;c.rescue_ring=o.rescue;c.wave=o.wave;c.growth=o.growth;c.max_batch=o.batch;
    c.focus29=o.focus29;c.confirm29=o.confirm29;
    c.workers=o.workers;c.stop=[](){return interrupted!=0;};
    c.recheck_merit=(std::min)(o.report,42.0);c.defer_below_merit=o.fast?o.report:0.;c.defer_recheck=true;return c;
}
inline int64_t minimum_core(const Geometry& g,const x16rings::Config& c){
    if(c.rescue_ring<=1)return -1;
    const auto radii=x16rings::detail::radii({g.base+g.parity,g.width,{}},c);
    return radii.at((std::min)(radii.size(),size_t(c.rescue_ring-1))-1);
}
inline U retained(const Options& o){
    if(o.divisor)return (o.rows+o.divisor-1)/o.divisor;
    return U((L(o.ppm)*o.rows+999999)/1000000);
}
struct Selection {
    std::vector<Ranked> meta;
    std::vector<x16rings::Row> rows;
    double probability=0,expected=0;
    L remaining=0;
};
inline Selection choose(const Geometry& g,const Options& o,const Model& model,L origin,const std::vector<U>& plane){
    g.bounds(origin,o.rows);
    Selection res;
    res.meta=rank(g,model,plane,o.rows,o.ppm,o.raw,o.workers,o.prefilter);
    res.meta.resize(retained(o));
    res.rows.reserve(res.meta.size());
    for(auto& row:res.meta){
        res.probability+=row.quality.prob;
        res.expected+=row.quality.tests;
        res.remaining+=row.quality.live;
        res.rows.push_back({g.row(origin+row.row)+g.parity,g.width,g.survivors(plane.data()+size_t(row.row)*g.stride)});
    }
    return res;
}
// Exact short form of the left endpoint. The primorial sign takes
// the last prime, not the number of primes. The anchor is one past mid.
inline std::string short_form(const Geometry& g,const mpz_class& origin,const mpz_class& left){
    const mpz_class anchor=origin+g.width/2+1;
    mpz_class unit;
    mpz_gcd(unit.get_mpz_t(),anchor.get_mpz_t(),g.step.get_mpz_t());
    const mpz_class d=g.step/unit,A=anchor/unit,off=anchor-left;
    if(unit<=1||d>UINT32_MAX)return {};  // unrestricted legacy CRT
    require(A*unit-off==left&&off>0&&d*unit==g.step,"short record");
    return A.get_str()+"*"+std::to_string(astra_prime_table(g.k).back())+
        "#"+(d==1?std::string{}:"/"+d.get_str())+"-"+off.get_str();
}
inline std::string record(const Geometry& g,const Options& opt,const Selection& sel,L origin,const x16rings::Gap& result){
    require(result.row<sel.meta.size()&&result.row<sel.rows.size(),"row metadata");
    const auto& row=sel.rows[result.row];
    const L index=origin+sel.meta[result.row].row;
    const mpz_class width=result.right-result.left;
    require(width>0&&result.left<=row.origin+g.width/2&&result.right>row.origin+g.width/2,"invalid gap");
    require(result.merit<opt.report||result.rechecked,"missing interior check");
    require(!result.pending,"pending interior check");
    std::ostringstream s;
    s<<std::setprecision(17)<<"{\"shift\":"<<g.shift<<",\"bits\":"<<g.live_bits<<",\"storage_bits\":"<<g.bits<<",\"prefix\":\""<<opt.prefix
      <<"\",\"offset\":\""<<g.offset.get_str()<<"\",\"primes\":"<<g.k<<",\"width\":"<<g.width
      <<",\"short\":\""<<short_form(g,row.origin,result.left)<<"\""
      <<",\"row\":"<<index<<",\"origin\":\""<<row.origin.get_str()<<"\",\"left\":\""<<result.left.get_str()
      <<"\",\"right\":\""<<result.right.get_str()<<"\",\"length\":\""<<width.get_str()<<"\",\"merit\":"<<result.merit
      <<",\"ring\":"<<result.ring<<",\"exterior\":"<<int(result.outside)<<",\"asym\":"<<int(result.asymmetric)
      <<",\"rechecked\":"<<int(result.rechecked)<<",\"endpoints\":\""<<(result.certain?"definite":"probable")
      <<"\",\"above_target\":"<<int(result.merit>opt.target)<<"}";
    return s.str();
}
} // namespace x16
