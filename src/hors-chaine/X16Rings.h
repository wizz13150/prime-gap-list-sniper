#pragma once
// T16. Center-out ladder and independent final checks. Host only, C++17 + libgmp.
// Mathematical contract: offsets contains every prime in [origin, origin + width).
// The Fermat callback may return false positives, never false negatives.
#include <gmpxx.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <limits>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

namespace x16rings {
using std::uint8_t;
using std::uint32_t;
using std::uint64_t;
using std::size_t;
using Verify=std::function<void(const std::vector<mpz_class>&,std::vector<uint8_t>&)>;

struct Row {
    mpz_class origin;
    uint32_t width;
    std::vector<uint32_t> offsets;
};
namespace detail {struct State;}
struct Config {
    std::function<void(uint64_t,const Row&,const detail::State&)> post30;
    uint32_t rescue_ring=2, wave=6, max_batch=16384;
    double growth=1.15;
    int reps=25;
    std::vector<uint32_t> radii;
    std::function<bool()> stop;
    uint32_t workers=1;
    double recheck_merit=42.0;
    // Explicit, potentially lossy proposal filter. 0 checks every Fermat hit.
    double defer_below_merit=0.;
    // H2. Leave the independent interval rebuild to the caller, off the device path.
    bool defer_recheck=false;
    unsigned burst27=1,flights27=1,fill27=1;
    unsigned priority28=0,drain28=0,lead28=0,period28=0;
    unsigned focus29=0,confirm29=0;
    double mean28=0.;
    std::function<bool()> requested28;
};
struct Gap {
    size_t row=0;
    mpz_class left,right;
    double merit=0.;
    uint32_t ring=0;
    bool certain=false,asymmetric=false,outside=false,rechecked=false;
    bool pending=false,proven=false;
};
struct Report {
    std::vector<Gap> gaps;
    uint64_t tests=0,batches=0,rescued=0,passed=0,pseudoprimes=0,dropped=0,host_tests=0;
    bool cancelled=false;
    std::vector<uint64_t> reached;
    uint64_t provisional_drops=0,provisional_low=0,repairs=0,checked_pairs=0,verified_low=0;
    uint64_t ladder_tests=0,closure_tests=0,rechecks=0,walk_tests=0,confirmations=0;
};
namespace detail {
constexpr uint32_t absent=UINT32_MAX;
struct Interrupted {};
inline void poll(const Config& cfg) {
    if(cfg.stop && cfg.stop())throw Interrupted{};
}
inline double logarithm(const mpz_class& n){
    long e=0;
    const auto f=mpz_get_d_2exp(&e,n.get_mpz_t());
    return std::log(f)+double(e)*std::log(2.);
}
inline double gap_merit(const mpz_class& a,const mpz_class& b){
    const mpz_class width=b-a;
    if(a<2||width<=0)throw std::runtime_error("T16 invalid endpoints");
    return width.get_d()/logarithm(a);
}

// Every ring is inclusive on both sides. For even widths the final offset at
// distance width/2 exists on the left only. A narrow final ring is never lost.
inline std::vector<uint32_t> radii(const Row& r,const Config& cfg){
    std::vector<uint32_t> out;
    const auto half=r.width/2;
    auto add=[&](uint64_t q){
        uint32_t v=uint32_t((std::min)(q,uint64_t(half)));
        if(out.empty()||out.back()<v)out.push_back(v);
    };
    if(cfg.radii.empty()){
        const mpz_class center=r.origin+half;
        const uint64_t bits=mpz_sizeinbase(center.get_mpz_t(),2);
        // BEACON 2030-bit reference, long final variant, in integer positions.
        for(uint64_t a:{1568u,4374u,7244u,10198u,13500u,17734u,22818u,31576u})
            add((a*bits+1015)/2030);
    }else{
        for(auto q:cfg.radii){add(q);if(out.back()==half)break;}
    }
    add(half);
    return out;
}

// GMP-verified positive candidates are sparse. Worker threads operate only on
// immutable inputs and disjoint result bytes. CUDA and stop() stay on the caller.
template<class Work> inline void parallel(size_t n,uint32_t threads,const Work& work){
    size_t count=(std::min)(n,size_t(threads));
    if(count<=1){for(size_t i=0;i<n;++i)work(i);return;}
    std::atomic<size_t> cursor{0};
    std::vector<std::exception_ptr> errors(count);
    auto worker=[&](size_t k){
        try{
            for(;;){
                const size_t j=cursor.fetch_add(1,std::memory_order_relaxed);
                if(j>=n)break;
                work(j);
            }
        }catch(...){errors[k]=std::current_exception();}
    };
    std::vector<std::thread> pool;
    pool.reserve(count-1);
    try{for(size_t j=1;j<count;++j)pool.emplace_back(worker,j);}
    catch(...){for(auto& t:pool)t.join();throw;}
    worker(0);
    for(auto& t:pool)t.join();
    for(auto& e:errors)if(e)std::rethrow_exception(e);
}

// A segment is scratch storage, not a radius limit. The GMP base moves by
// exactly the number of positions exhausted. No narrowing of a distance to u32.
inline const std::vector<uint32_t>& trial_primes(){
    static const std::vector<uint32_t> table=[] {
        constexpr uint32_t cap=1000000;
        std::vector<uint8_t> dead(cap+1);
        std::vector<uint32_t> primes;
        for(uint32_t p=2;p<=cap;++p)if(!dead[p]){
            primes.push_back(p);
            if(p<=cap/p)for(uint32_t j=p*p;j<=cap;j+=p)dead[j]=1;
        }
        return primes;
    }();
    return table;
}
struct End {mpz_class n;int status=0;};
inline End walk(mpz_class start,bool descending,const Config& cfg,Report& report){
    const uint32_t chunk=start<=1000000u?256u:32768u;
    const auto& primes=trial_primes();
    std::vector<uint8_t> dead(chunk);
    for(;;){
        poll(cfg);
        if(start<2)throw std::runtime_error("T16 no left endpoint: inconsistent survivors");
        const uint32_t n=descending && start<chunk+1?uint32_t(start.get_ui()-1):chunk;
        mpz_class lo=start;
        if(descending)lo-=n-1;
        const mpz_class hi=lo+(n-1);
        std::fill_n(dead.begin(),n,uint8_t(0));
        for(auto p:primes){
            if(hi<=UINT32_MAX && uint64_t(p)*p>hi.get_ui())break;
            const auto mod=uint32_t(mpz_fdiv_ui(lo.get_mpz_t(),p));
            uint32_t j=mod?p-mod:0;
            if(lo<=p && lo.get_ui()+j==p)j+=p; // a prime is not its own witness
            for(;j<n;j+=p)dead[j]=1;
        }
        for(uint32_t k=0;k<n;++k){
            const auto j=descending?n-1-k:k;
            if(dead[j])continue;
            poll(cfg);
            mpz_class v=lo+j;
            ++report.host_tests;++report.walk_tests;
            int status=mpz_probab_prime_p(v.get_mpz_t(),cfg.reps);
            if(status)return {std::move(v),status};
        }
        if(descending)start-=n;else start+=n;
    }
}

// H2 segmented. Neither the size of the interval nor the position of its end is narrowed.
inline bool interior_clear(const mpz_class& left,const mpz_class& right,uint32_t threads,int reps){
    if(left<=1000000u||right<=left+1||threads<1||reps<1)
        throw std::invalid_argument("X18 interior check domain");
    std::atomic<bool> found{false};
    const uint32_t chunk=262144;
    for(mpz_class lo=left+1;lo<right;lo+=chunk){
        const mpz_class rest=right-lo;
        const uint32_t n=rest>chunk?chunk:uint32_t(rest.get_ui());
        std::vector<uint8_t> dead(n);
        for(auto p:trial_primes()){
            const auto residue=uint32_t(mpz_fdiv_ui(lo.get_mpz_t(),p));
            for(uint32_t j=residue?p-residue:0;j<n;j+=p)dead[j]=1;
        }
        std::vector<uint32_t> live;
        for(uint32_t j=0;j<n;++j)if(!dead[j])live.push_back(j);
        parallel(live.size(),threads,[&](size_t k){
            if(found.load(std::memory_order_relaxed))return;
            mpz_class v=lo+live[k];
            if(mpz_probab_prime_p(v.get_mpz_t(),reps))found.store(true,std::memory_order_relaxed);
        });
        if(found.load())return false;
    }
    return true;
}


struct State {
    size_t l=0,r=0;
    uint32_t a=absent,b=absent,tier=0,hit=0;
    int sa=0,sb=0;
    bool drop=false;
    double size=0;
    std::vector<uint32_t> limits;
    // l is one past the next candidate on the left, r is the next on the right.
    // Once an endpoint is found only the other side can affect the answer.
    uint32_t peek(const Row& row) const {
        const auto mid=row.width/2u;
        uint32_t x=(a==absent&&l)?row.offsets[l-1]:absent;
        uint32_t y=(b==absent&&r<row.offsets.size())?row.offsets[r]:absent;
        if(x==absent)return y;
        if(y==absent)return x;
        return mid-x<=y-mid?x:y;
    }
    static uint32_t dist(const Row& row,uint32_t x){
        const auto c=row.width/2u;
        return x<=c?c-x:x-c;
    }
};
struct Query {
    size_t row;
    uint32_t off;
    size_t index;
    uint8_t status;
};

inline void finish(size_t i,const Row& row,const State& v,const Config& cfg,Report& out){
    End a,b;
    if(v.a==absent)a=walk(row.origin-1,true,cfg,out);
    else {a.n=row.origin+v.a;a.status=v.sa;}
    if(v.b==absent)b=walk(row.origin+row.width,false,cfg,out);
    else {b.n=row.origin+v.b;b.status=v.sb;}
    const bool fast=cfg.defer_below_merit>0;
    const bool interior=v.a!=absent && v.b!=absent;
    if(fast && interior && (a.status==3||b.status==3) &&
       gap_merit(a.n,b.n)<cfg.defer_below_merit){
        ++out.provisional_low;++out.dropped;
        return;
    }
    if(fast){
        ++out.checked_pairs;
        auto confirm=[&](End& endpoint,bool descending){
            if(endpoint.status!=3)return;
            poll(cfg);
            ++out.host_tests;++out.confirmations;
            endpoint.status=mpz_probab_prime_p(endpoint.n.get_mpz_t(),cfg.reps);
            if(!endpoint.status){
                // First base-2 positive was composite. Do not lose the row or
                // assume anything about the rest of the speculative wave.
                ++out.pseudoprimes;++out.repairs;
                if(descending)--endpoint.n;else ++endpoint.n;
                endpoint=walk(endpoint.n,descending,cfg,out);
            }
        };
        confirm(a,true);confirm(b,false);
    }
    if(!a.status||a.status>2||!b.status||b.status>2)
        throw std::runtime_error("T16 unresolved endpoint");
    Gap g;
    g.row=i;g.left=std::move(a.n);g.right=std::move(b.n);
    const mpz_class center=row.origin+row.width/2u;
    if(g.left>center||g.right<=center)throw std::runtime_error("T16 center mismatch");
    g.merit=gap_merit(g.left,g.right);
    if(fast && g.merit<cfg.defer_below_merit){
        ++out.verified_low;++out.dropped;
        return;
    }
    g.asymmetric=(center-g.left)!=(g.right-center);
    const bool inside_a=g.left>=row.origin,inside_b=g.right<row.origin+row.width;
    g.outside=!inside_a||!inside_b;
    g.ring=uint32_t(v.limits.size()+1);
    if(inside_a||inside_b){
        uint32_t first=absent;
        if(inside_a){mpz_class d=center-g.left;first=uint32_t(d.get_ui());}
        if(inside_b){mpz_class d=g.right-center;first=(std::min)(first,uint32_t(d.get_ui()));}
        g.ring=1u+uint32_t(std::lower_bound(v.limits.begin(),v.limits.end(),first)-v.limits.begin());
    }
    // For shortlisted records, independently rebuild the entire interval.
    // This also catches an omitted survivor or a negative arithmetic fault.
    g.proven=a.status==2 && b.status==2;
    if(fast || g.merit>=cfg.recheck_merit || g.left<=1000000u){
        ++out.rechecks;
        if(cfg.defer_recheck && g.left>1000000u)g.pending=true;
        else{
            auto check=walk(g.left+1,false,cfg,out);
            if(check.n!=g.right)throw std::runtime_error("T16 interior probable prime or missing endpoint");
            g.rechecked=true;
        }
    }
    g.certain=g.rechecked && g.proven;
    if(inside_a||inside_b)++out.rescued;else ++out.passed;
    out.gaps.push_back(std::move(g));
}
} // namespace detail

inline Report run(const std::vector<Row>& rows,const Verify& verify,const Config& cfg={}){
    using namespace detail;
    if(!verify||!cfg.wave||!cfg.max_batch||!cfg.rescue_ring||!cfg.workers||
       cfg.reps<1||!std::isfinite(cfg.growth)||cfg.growth<1||
       !std::isfinite(cfg.recheck_merit)||cfg.recheck_merit<0||
       !std::isfinite(cfg.defer_below_merit)||cfg.defer_below_merit<0||
       cfg.radii.size()>=size_t(UINT32_MAX)-1)
        throw std::invalid_argument("T16 bad ring configuration");
    for(size_t i=1;i<cfg.radii.size();++i)
        if(cfg.radii[i-1]>=cfg.radii[i])throw std::invalid_argument("T16 radii must increase");
    Report report;
    try {
        poll(cfg);
        std::vector<State> states(rows.size());
        std::vector<size_t> active,next;
        active.reserve(rows.size());next.reserve(rows.size());
        for(size_t i=0;i<rows.size();++i){
            const auto& row=rows[i];
            if(row.origin<2||row.width==0)throw std::invalid_argument("T16 empty or negative domain");
            for(size_t j=0;j<row.offsets.size();++j)
                if(row.offsets[j]>=row.width||(j&&row.offsets[j-1]>=row.offsets[j]))
                    throw std::invalid_argument("T16 unsorted, repeated or out-of-range survivor");
            auto& v=states[i];
            v.l=v.r=size_t(std::upper_bound(row.offsets.begin(),row.offsets.end(),row.width/2u)-row.offsets.begin());
            v.limits=radii(row,cfg);v.size=cfg.wave;
            if(report.reached.size()<v.limits.size())report.reached.resize(v.limits.size(),0);
            ++report.reached[0];active.push_back(i);
        }
        std::vector<Query> jobs;
        std::vector<mpz_class> numbers;
        std::vector<uint8_t> flags;
        std::vector<size_t> positives;
        auto flush=[&](){
            if(jobs.empty())return;
            poll(cfg);
            if(!numbers.empty()){
                flags.clear();
                verify(numbers,flags);
                ++report.batches;report.tests+=numbers.size();
                if(flags.size()!=numbers.size())throw std::runtime_error("T16 wrong number of observations");
                for(uint8_t flag:flags)if(flag>1)throw std::runtime_error("T16 non-binary observation");
                poll(cfg);
                positives.clear();
                for(size_t j=0;j<jobs.size();++j){
                    const auto idx=jobs[j].index;
                    if(idx!=SIZE_MAX && flags[idx]){
                        if(cfg.defer_below_merit>0)jobs[j].status=3; // provisional only
                        else positives.push_back(j);
                    }
                }
                parallel(positives.size(),cfg.workers,[&](size_t k){
                    auto& q=jobs[positives[k]];
                    q.status=uint8_t(mpz_probab_prime_p(numbers[q.index].get_mpz_t(),cfg.reps));
                });
                report.host_tests+=positives.size();
                report.confirmations+=positives.size();
                for(auto j:positives)if(!jobs[j].status)++report.pseudoprimes;
            }
            // Consume in submission order, even if a worker finished later.
            // A second hit within the same speculative wave can close the gap.
            for(const auto& q:jobs)if(q.status){
                auto& v=states[q.row];
                if(v.drop)continue;
                if(!v.hit){
                    v.hit=v.tier+1;
                    if(v.hit<cfg.rescue_ring){
                        if(q.status==3)++report.provisional_drops;
                        v.drop=true;
                        ++report.dropped;
                        continue;
                    }
                    v.size=cfg.wave;
                }
                if(q.off<=rows[q.row].width/2u){
                    if(v.a==absent){v.a=q.off;v.sa=q.status;}
                }else if(v.b==absent){v.b=q.off;v.sb=q.status;}
            }
            jobs.clear();numbers.clear();
        };
        while(!active.empty()){
            next.clear();
            for(size_t i:active){
                auto& v=states[i];
                if(v.drop)continue;
                poll(cfg);
                const auto& row=rows[i];
                const uint32_t first=v.peek(row);
                if(!v.hit){
                    while(v.tier<v.limits.size() &&
                          (first==absent || State::dist(row,first)>v.limits[v.tier])){
                        ++v.tier;
                        if(v.tier<v.limits.size())++report.reached[v.tier];
                    }
                }
                if(first==absent){finish(i,row,v,cfg,report);continue;}
                if(!v.hit&&v.tier==v.limits.size())throw std::runtime_error("T16 missing final ring");
                const size_t quota=size_t((std::min)(double(cfg.max_batch),std::ceil(v.size)));
                // Never split a row across two grids in the same wave.
                if(jobs.size()>size_t(cfg.max_batch)-quota)flush();
                for(size_t n=0;n<quota;++n){
                    const auto x=v.peek(row);
                    if(x==absent||(!v.hit && State::dist(row,x)>v.limits[v.tier]))break;
                    if(x<=row.width/2u)--v.l;else ++v.r;
                    mpz_class value=row.origin+x;
                    if(mpz_even_p(value.get_mpz_t())){
                        if(value==2)jobs.push_back({i,x,SIZE_MAX,2});
                        continue;
                    }
                    jobs.push_back({i,x,numbers.size(),0});
                    numbers.push_back(std::move(value));
                    if(v.hit)++report.closure_tests;else ++report.ladder_tests;
                }
                v.size=(std::min)(double(cfg.max_batch),v.size*cfg.growth);
                next.push_back(i);
            }
            flush();
            active.swap(next);
        }
        poll(cfg);
        if(report.rescued+report.passed+report.dropped!=rows.size() ||
           report.rescued+report.passed!=report.gaps.size() ||
           report.tests!=report.ladder_tests+report.closure_tests)
            throw std::runtime_error("T16 nonconserving ring report");
        std::sort(report.gaps.begin(),report.gaps.end(),[](const Gap& a,const Gap& b){return a.row<b.row;});
    }catch(const Interrupted&){
        report.cancelled=true;
        report.gaps.clear();
    }
    return report;
}
} // namespace x16rings
