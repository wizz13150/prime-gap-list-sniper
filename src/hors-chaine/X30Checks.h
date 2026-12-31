#pragma once
#include "X18Pool.h"
#include <atomic>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <thread>
namespace x18 {
struct Times30 {L initial=0,live=0;double sieve=0,gmp=0,ends=0,wait=0;};
// Independent segmented sieve, no GPU masks or position lists are reused.
inline std::vector<uint8_t> sieve30(const mpz_class& lo,U n,U depth,U lanes,L& initial){
    require(lo>1000000u&&n>0&&n<=262144u&&depth>=1000000u&&depth<=1000000000u&&lanes&&lanes<=64,"check sieve bounds");
    const auto& base=trial_primes();
    std::vector<uint8_t> dead(n,0);
    for(U p:base){
        U r=U(mpz_fdiv_ui(lo.get_mpz_t(),p));
        for(U j=r?p-r:0;j<n;j+=p)dead[j]=1;
    }
    initial+=L(std::count(dead.begin(),dead.end(),uint8_t(0)));
    if(depth==1000000u)return dead;
    // Above this limit every prime is larger than one interval chunk.
    constexpr U span=1u<<20;
    const U blocks=(depth-1000000u+span-1)/span;
    const U used=(std::min)(lanes,blocks);
    std::vector<std::vector<uint8_t>> marks(used,std::vector<uint8_t>(n));
    const bool tiny=lo<=depth;
    const U low=tiny?U(lo.get_ui()):0;
    parallel(used,used,[&](size_t lane){
        auto& dst=marks[lane];
        std::vector<uint8_t> seg(span/2);
        for(U k=U(lane);k<blocks;k+=used){
            const U a=1000001u+span*k,b=(std::min)(a+span,depth+1);
            if(a>=b)continue;
            const U count=(b-a+1)/2;
            std::fill_n(seg.begin(),count,uint8_t(0));
            for(U p:base){
                if(p==2)continue;
                if(L(p)*p>=b)break;
                U j=(std::max)(p*p,((a+p-1)/p)*p);
                if(!(j&1))j+=p;
                for(;j<b;j+=p+p)seg[(j-a)/2]=1;
            }
            for(U i=0;i<count;++i)if(!seg[i]){
                const U p=a+2*i;
                U r=U(mpz_fdiv_ui(lo.get_mpz_t(),p)),j=r?p-r:0;
                if(j<n&&(!tiny||low+j!=p))dst[j]=1;
            }
        }
    });
    for(const auto& mask:marks)for(U i=0;i<n;++i)dead[i]|=mask[i];
    return dead;
}
inline bool clear30(const mpz_class& left,const mpz_class& right,U depth,U lanes,int reps,Times30& times){
    require(left>1000000u&&right>left+1&&reps>=1,"check interval");
    std::atomic<bool> found{false};
    for(mpz_class lo=left+1;lo<right;lo+=262144u){
        const mpz_class size=right-lo;
        U n=size>262144u?262144u:U(size.get_ui());
        auto stamp=Time::now();
        auto dead=sieve30(lo,n,depth,lanes,times.initial);
        std::vector<U> live;
        for(U i=0;i<n;++i)if(!dead[i])live.push_back(i);
        times.sieve+=ms(stamp);times.live+=live.size();
        stamp=Time::now();
        parallel(live.size(),lanes,[&](size_t i){
            if(found.load(std::memory_order_relaxed))return;
            const mpz_class y=lo+live[i];
            if(mpz_probab_prime_p(y.get_mpz_t(),reps))found.store(true,std::memory_order_relaxed);
        });
        times.gmp+=ms(stamp);
        if(found.load())return false;
    }
    return true;
}
struct Job30 {
    L index;
    Row row;
    State state;
    double offer=0,pair=0;
    Report outcome;
    Times30 cost;
};
// One owner publishes. The worker holds only the origin, width and state,
// never a borrowed reference to a recycled slot. No waiting on add().
class Post30 {
    Config cfg;
    const U lanes,depth;
    const Time::time_point epoch;
    std::mutex guard;
    std::condition_variable cv;
    std::deque<Job30> waiting,ready;
    bool closed=false,abandon=false;
    std::exception_ptr error;
    std::atomic<double> pair_ms{0.};
    std::thread worker;
    void loop()noexcept{
        try{
            for(;;){
                Job30 job;
                {
                    std::unique_lock<std::mutex> l(guard);
                    cv.wait(l,[&]{return closed||!waiting.empty();});
                    if(abandon||waiting.empty())return;
                    job=std::move(waiting.front());waiting.pop_front();
                }
                job.cost.wait=ms(epoch)-job.offer;
                auto now=Time::now();
                finish(0,job.row,job.state,cfg,job.outcome);
                job.cost.ends=ms(now);
                if(!job.outcome.gaps.empty()){
                    auto& g=job.outcome.gaps.front();
                    job.pair=ms(epoch);
                    if(!pair_ms.load())pair_ms.store(job.pair);
                    if(g.pending){
                        require(clear30(g.left,g.right,depth,lanes,cfg.reps,job.cost),"T30 independent interval contains a probable prime");
                        g.pending=false;g.rechecked=true;g.certain=g.proven;
                    }
                    require(g.rechecked,"T30 unverified gap");
                }
                {std::lock_guard<std::mutex> lock(guard);ready.push_back(std::move(job));}
                cv.notify_one();
            }
        }catch(...){
            {std::lock_guard<std::mutex> lock(guard);error=std::current_exception();}
            cv.notify_all();
        }
    }
    void close(bool abort){
        if(!worker.joinable())return;
        {std::lock_guard<std::mutex> lock(guard);closed=true;abandon=abort;}
        cv.notify_one();worker.join();
    }
public:
    Times30 cost;
    L posted=0,completed=0,peak=0,drops=0,passed=0,rescued=0,repairs=0,walked=0;
    double first_offer=0,tail_ms=0,enqueue_ms=0;
    Post30(const Config& c,U bound,Time::time_point start):
        cfg(c),lanes(c.confirm29?c.confirm29:(std::min)(3u,c.workers)),depth(bound),epoch(start){
        require(c.defer_below_merit>0&&c.defer_recheck&&lanes>=1&&lanes<=64&&bound>=1000000&&bound<=1000000000,"T30 asynchronous config");
        cfg.post30={};cfg.stop={};cfg.requested28={};cfg.workers=lanes;
        worker=std::thread([this]{loop();});
    }
    Post30(const Post30&)=delete;
    ~Post30(){close(true);}
    double first_pair()const{return pair_ms.load();}
    void add(L idx,const Row& row,const State& v){
        const auto stamp=Time::now();
        Job30 job;job.offer=ms(epoch);job.index=idx;job.row.origin=row.origin;job.row.width=row.width;job.state=v;
        if(!posted)first_offer=job.offer;
        {
            std::lock_guard<std::mutex> lock(guard);
            if(error)std::rethrow_exception(error);
            require(!closed,"T30 closed queue");
            waiting.push_back(std::move(job));
        }
        ++posted;peak=(std::max)(peak,posted-completed);
        cv.notify_one();enqueue_ms+=ms(stamp);
    }
    template<class Commit> void collect(Commit&& commit){
        std::deque<Job30> output;
        {
            std::lock_guard<std::mutex> lock(guard);
            if(error)std::rethrow_exception(error);
            output.swap(ready);
        }
        for(auto& j:output){
            const auto& r=j.outcome;
            require(r.passed+r.rescued+r.dropped==1&&r.gaps.size()==r.passed+r.rescued,"T30 result accounting");
            if(!r.gaps.empty())commit(j.index,j.row.origin,r.gaps.front(),j.pair);
            ++completed;drops+=r.dropped;passed+=r.passed;rescued+=r.rescued;
            repairs+=r.repairs;walked+=r.walk_tests;
            cost.initial+=j.cost.initial;cost.live+=j.cost.live;
            cost.sieve+=j.cost.sieve;cost.gmp+=j.cost.gmp;cost.ends+=j.cost.ends;cost.wait+=j.cost.wait;
        }
    }
    template<class Commit> void drain(Commit&& commit){
        auto stamp=Time::now();
        // Keep publishing completed records while the last checks run.
        {std::lock_guard<std::mutex> lock(guard);closed=true;}
        cv.notify_one();
        while(completed<posted){
            collect(commit);
            if(completed<posted){
                std::unique_lock<std::mutex> lock(guard);
                cv.wait(lock,[&]{return !ready.empty()||error;});
            }
        }
        close(false);collect(commit);
        tail_ms=ms(stamp);
        require(completed==posted&&completed==drops+passed+rescued,"T30 incomplete drain");
    }
};
} // namespace x18
