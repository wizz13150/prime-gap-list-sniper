#pragma once
#include "X18Checks.h"
#include <condition_variable>
#include <mutex>
namespace x18 {
using x16rings::Row;
using x16rings::Config;
using x16rings::Report;
using namespace x16rings::detail;
struct Slot {
    Row row;
    L index=0;
    State v;
    void reset(const Config& cfg){
        require(row.width&&row.origin>2&&(row.offsets.empty()||row.offsets.back()<row.width),"bad row");
        v={};
        v.l=v.r=size_t(std::upper_bound(row.offsets.begin(),row.offsets.end(),row.width/2)-row.offsets.begin());
        v.limits=radii(row,cfg);v.size=cfg.wave;
    }
};
struct Part {Slot slot;size_t from,count;};
struct Flight {
    std::vector<Part> parts;
    std::vector<U> offsets,words;
    std::vector<uint8_t> flags;
    size_t count()const{return offsets.size();}
    double prepare_ms=0;
};
struct Stats {
    L deferred30=0;
    L focus_groups29=0,focus_full29=0,focus_tests29=0,focus_rows29=0;
    L working_peak29=0,fresh29=0,carry29=0;
    L heads28=0,skipped28=0,mature28=0,closed28=0,drain_tests28=0,drain_calls28=0;
    L old_ready28=0,passed_first28=0,hit28=0,max_age28=0,largest28=0;
    double drain_ms28=0.;
    L burst_groups27=0,burst_extra27=0,burst_waste27=0;
    L inserted=0,retired=0,calls=0,physical=0,full=0,near_full=0,tested=0;
    double submit_ms=0,prepare_ms=0,exposed_ms=0,consume_ms=0,feed_ms=0,finish_ms=0;
    Report outcome;
};
// One row lives in exactly one place (ready, compiling, in-flight, or retired).
// Only the producer thread owns ready during submit. CPU packing of the next
// batch never reads the current result. The driver owns the CUDA context.
inline Flight prepare(std::deque<Slot>& ready,const Config& cfg,U pitch){
    auto start=Time::now();
    Flight f;
    const size_t cap=cfg.max_batch;
    f.offsets.reserve(cap);f.words.resize(cap*pitch);
    std::array<U,512> origin{};
    require(pitch>0&&pitch<=origin.size(),"X18 input pitch");
    while(!ready.empty() && f.count()<cap){
        auto& slot=ready.front();auto& v=slot.v;const auto& row=slot.row;
        const U first=v.peek(row);
        if(!v.hit)while(v.tier<v.limits.size()&&(first==absent||State::dist(row,first)>v.limits[v.tier]))++v.tier;
        const size_t begin=f.count();
        if(first!=absent){
            require(v.hit||v.tier<v.limits.size(),"missing ring");
            const size_t quota=(std::min)(cap,size_t(std::ceil(v.size)));
            // Keep every speculative wave intact, including a partial ring.
            const auto left=v.l,right=v.r;
            bool spill=false;
            for(size_t n=0;n<quota;++n){
                const U x=v.peek(row);
                if(x==absent||(!v.hit&&State::dist(row,x)>v.limits[v.tier]))break;
                if(f.count()==cap){spill=true;break;}
                if(x<=row.width/2)--v.l;else ++v.r;
                f.offsets.push_back(x);
            }
            if(spill){v.l=left;v.r=right;f.offsets.resize(begin);break;}
            require(f.count()>begin,"X18 empty wave");
            pack(row.origin,origin.data(),pitch);
            for(size_t i=begin;i<f.count();++i){
                U* dst=f.words.data()+i*pitch;
                std::memcpy(dst,origin.data(),4u*pitch);
                L a=L(dst[0])+f.offsets[i];dst[0]=U(a);a>>=32;
                for(U k=1;a&&k<pitch;++k){a+=dst[k];dst[k]=U(a);a>>=32;}
                require(a==0&&(dst[0]&1u),"X18 invalid packed candidate");
            }
            v.size=(std::min)(double(cap),v.size*cfg.growth);
        }
        f.parts.push_back({std::move(slot),begin,f.count()-begin});
        ready.pop_front();
    }
    f.words.resize(f.count()*pitch);
    f.prepare_ms=ms(start);return f;
}
// One persistent producer per campaign. No thread creation on each small tail.
// The future is retrieved before the consumer touches ready again. On unwinding,
// the destructor joins the only producer before the ready queue goes away.
class Producer {
    std::mutex lock;
    std::condition_variable cv;
    std::packaged_task<Flight()> job;
    bool closed=false;
    std::thread worker;
    void loop(){
        for(;;){
            std::packaged_task<Flight()> task;
            {
                std::unique_lock<std::mutex> hold(lock);
                cv.wait(hold,[&]{return closed||job.valid();});
                if(!job.valid())return;
                task=std::move(job);
            }
            task();
        }
    }
public:
    Producer():worker([this]{loop();}){}
    ~Producer(){
        {std::lock_guard<std::mutex> hold(lock);closed=true;}
        cv.notify_one();worker.join();
    }
    template<class F> std::future<Flight> queue(F f){
        std::packaged_task<Flight()> task(std::move(f));
        auto answer=task.get_future();
        {std::lock_guard<std::mutex> hold(lock);require(!job.valid(),"X18 producer busy");job=std::move(task);}
        cv.notify_one();return answer;
    }
};
template<class Submit,class Next,class Emit,class Progress>
Stats reservoir(const Config& cfg,U pitch,U active,U grid,Submit submit,Next next,Emit emit,Progress progress){
    require(active>=1&&grid&&cfg.wave>0&&cfg.max_batch>=cfg.wave&&cfg.max_batch<=32768&&cfg.rescue_ring&&
        cfg.workers&&cfg.reps>0&&cfg.growth>=1.&&std::isfinite(cfg.growth),"X18 pool config");
    Stats s;auto& out=s.outcome;
    std::deque<Slot> ready;
    Producer producer;
    bool ended=false;
    auto feed=[&](size_t occupied){
        while(!ended&&ready.size()+occupied<active){
            Slot x;
            if(!next(x)){ended=true;break;}
            x.reset(cfg);ready.push_back(std::move(x));++s.inserted;
        }
    };
    auto consume=[&](Flight& f){
        if(!f.count())return;
        require(f.flags.size()==f.count()&&*std::max_element(f.flags.begin(),f.flags.end())<=1,"bad PRP flags");
        if(!(cfg.defer_below_merit>0)){
            std::vector<size_t> pos;
            for(size_t i=0;i<f.count();++i)if(f.flags[i])pos.push_back(i);
            parallel(pos.size(),cfg.workers,[&](size_t k){
                size_t i=pos[k];mpz_class x;
                mpz_import(x.get_mpz_t(),pitch,-1,4,0,0,f.words.data()+i*pitch);
                f.flags[i]=uint8_t(mpz_probab_prime_p(x.get_mpz_t(),cfg.reps));
            });
            out.host_tests+=pos.size();out.confirmations+=pos.size();
            for(auto i:pos)if(!f.flags[i])++out.pseudoprimes;
        }
    };
    auto retire=[&](Slot& x){
        if(!x.v.drop){
            finish(0,x.row,x.v,cfg,out);
            if(!out.gaps.empty()){emit(x,out.gaps.back());out.gaps.clear();}
        }
        ++s.retired;
    };
    try{
        poll(cfg);feed(0);
        Flight cur=prepare(ready,cfg,pitch);
        while(!cur.parts.empty()){
            poll(cfg);
            std::future<Flight> ahead;
            if(cur.count()&&!ready.empty())ahead=producer.queue([&]{return prepare(ready,cfg,pitch);});
            if(cur.count()){
                const auto before=Time::now();
                submit(cur.words,U(cur.count()),cur.flags);
                s.submit_ms+=ms(before);++s.calls;s.tested+=cur.count();
                s.physical+=(cur.count()+grid-1)/grid;
                s.full+=cur.count()/grid;
                s.near_full+=cur.count()/grid+((cur.count()%grid)*100>=99*grid);
                out.tests+=cur.count();++out.batches;
                consume(cur);
            }
            Flight nextFlight;
            if(ahead.valid()){const auto wait=Time::now();nextFlight=ahead.get();s.exposed_ms+=ms(wait);}
            s.prepare_ms+=cur.prepare_ms;
            for(auto& part:cur.parts){
                auto& slot=part.slot;auto& v=slot.v;
                (v.hit?out.closure_tests:out.ladder_tests)+=part.count;
                for(size_t i=part.from;i<part.from+part.count;++i){
                    if(!cur.flags[i])continue;
                    const int status=cfg.defer_below_merit>0?3:cur.flags[i];
                    if(!v.hit){
                        v.hit=v.tier+1;
                        if(v.hit<cfg.rescue_ring){
                            if(status==3)++out.provisional_drops;
                            ++out.dropped;v.drop=true;break;
                        }
                        v.size=cfg.wave;
                    }
                    const U off=cur.offsets[i];
                    if(off<=slot.row.width/2){if(v.a==absent){v.a=off;v.sa=status;}}
                    else if(v.b==absent){v.b=off;v.sb=status;}
                }
                if(v.drop||v.peek(slot.row)==absent)retire(slot);
                else ready.push_back(std::move(slot));
            }
            progress(s);poll(cfg);
            feed(nextFlight.parts.size());
            if(nextFlight.parts.empty()){
                const auto wait=Time::now();
                nextFlight=prepare(ready,cfg,pitch);s.exposed_ms+=ms(wait);
            }
            cur=std::move(nextFlight);
        }
        require(ended&&ready.empty()&&s.retired==s.inserted&&out.tests==out.ladder_tests+out.closure_tests&&
                out.dropped+out.passed+out.rescued==s.retired,"X18 missing or duplicate rows");
    }catch(const Interrupted&){out.cancelled=true;}
    return s;
}
}

