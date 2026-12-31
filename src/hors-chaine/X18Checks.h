#pragma once
#include "X16Host.h"
#include <future>
#include <deque>
namespace x18 {
using namespace x16;
using Gap=x16rings::Gap;
// Bound CPU and outstanding memory irrespective of how low the report threshold is.
// All writes and all chain callbacks run on the scheduling thread, never the GMP thread.
class Checks {
    struct Pending {
        Gap gap;
        std::future<bool> clear;
        std::function<void(const Gap&)> commit;
    };
    std::deque<Pending> q;
    const unsigned lanes,parallel_checks;
    int reps;
    void finish(size_t index){
        auto& work=q.at(index);
        require(work.clear.get(),"X18 independent interval contains a probable prime");
        work.gap.pending=false;
        work.gap.rechecked=true;
        work.gap.certain=work.gap.proven;
        work.commit(work.gap);
        ++completed;
        q.erase(q.begin()+index);
    }
public:
    L queued=0,completed=0;
    double wait_ms=0,stall30=0;
    explicit Checks(const x16rings::Config& c):lanes(c.confirm29?c.confirm29:(std::min)(3u,c.workers)),
        parallel_checks(c.confirm29>3?1u:2u),reps(c.reps){}
    void poll(bool all=false){
        const auto start=Time::now();
        for(size_t i=0;i<q.size();){
            if(all||q[i].clear.wait_for(std::chrono::seconds(0))==std::future_status::ready)finish(i);
            else ++i;
        }
        wait_ms+=ms(start);
    }
    void add(const Gap& g,std::function<void(const Gap&)> commit){
        if(!g.pending){require(g.rechecked,"X18 unchecked record");commit(g);return;}
        poll();
        if(q.size()>=parallel_checks){
            const auto start=Time::now();finish(0);double dt=ms(start);wait_ms+=dt;stall30+=dt;
        }
        auto task=std::async(std::launch::async,[a=g.left,b=g.right,n=lanes,r=reps]{
            return x16rings::detail::interior_clear(a,b,n,r);
        });
        q.push_back({g,std::move(task),std::move(commit)});++queued;
    }
    void drain(){poll(true);require(queued==completed,"X18 missing confirmations");}
};
}

