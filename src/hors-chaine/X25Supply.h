#pragma once
#include "X24Pool.h"
#include <atomic>
#include <memory>
#include <cstdlib>

namespace x18 {
// Only the control thread publishes counters and verified gaps. The worker
// threads operate on a single sieve handle and immutable job parameters.
struct Span25 {
    const U* p;
    size_t n;
    const U* data() const {return p;}
    size_t size() const {return n;}
};

struct Frame25 {
    L ordinal=0,at=0;
    U slot=0;
    float tm[3]{};
    double sieve=0;
};
struct Prepared25 {
    Frame25 frame;
    std::vector<Slot> slots;
    std::vector<U> bases;
    double probability=0,expected=0,rank=0,stage=0,audit=0;
    L live=0,fp=14695981039346656037ull;
};
struct Snapshot25 {
    L marked=0,ranked=0;
    U queue=0,peak=0;
    double overlap=0;
};
// Measures host call intersection, including waits. CUDA event durations
// remain separate and may themselves include waits on the shared device.
class Timeline25 {
    std::mutex guard;
    unsigned mask=0;
public:
    struct Times27 {double overlap=0,busy=0,dual=0,idle=0,longest=0,first=0,last=0;};
private:
    Times27 sums;
    Time::time_point epoch=Time::now(),last=epoch;
    void change(unsigned bit,bool on){
        std::lock_guard<std::mutex> l(guard);
        const auto now=Time::now();
        const double elapsed=std::chrono::duration<double,std::milli>(now-last).count();
        const double t=std::chrono::duration<double,std::milli>(now-epoch).count();
        if((mask&1)&&(mask&6))sums.overlap+=elapsed;
        if((mask&6)==6)sums.dual+=elapsed;
        if(mask&6)sums.busy+=elapsed;
        if(on&&bit!=1&&!(mask&6)){
            if(!sums.last)sums.first=t;
            else {sums.idle+=t-sums.last;sums.longest=(std::max)(sums.longest,t-sums.last);}
        }
        last=now;
        if(on)mask|=bit;else mask&=~bit;
        if(!on&&bit!=1&&!(mask&6))sums.last=t;
    }
public:
    class Call {
        Timeline25& t;
        unsigned bit;
    public:
        Call(Timeline25& t,unsigned b):t(t),bit(b){t.change(bit,true);}
        ~Call(){t.change(bit,false);}
        Call(const Call&)=delete;
    };
    Times27 snapshot(){
        std::lock_guard<std::mutex> l(guard);
        auto r=sums;const double age=ms(last);
        if((mask&1)&&(mask&6))r.overlap+=age;
        if((mask&6)==6)r.dual+=age;
        if(mask&6)r.busy+=age;
        return r;
    }
    double overlap(){return snapshot().overlap;}
};

// CPU audit is intentionally independent of device bases, axes and lookup.
// Partition the full prime list, then OR the two endpoint masks exactly.
inline void audit25(const Geometry& g,const Options& o,const std::vector<U>& primes,L at,Span25 bitmap){
    const U n=o.rows>1?2:1,lanes=(std::min)(o.workers,8u);
    std::vector<std::vector<uint8_t>> part(lanes,std::vector<uint8_t>(size_t(n)*g.width));
    const mpz_class origin[]={g.row(at)+g.parity,g.row(at+o.rows-1)+g.parity};
    parallel(lanes,lanes,[&](size_t k){
        const size_t end=primes.size()*(k+1)/lanes;
        for(size_t i=primes.size()*k/lanes;i<end;++i){
            U p=primes[i];
            for(U side=0;side<n;++side){
                auto* flags=part[k].data()+size_t(side)*g.width;
                U a=U(mpz_fdiv_ui(origin[side].get_mpz_t(),p));
                for(L j=a?p-a:0;j<g.width;j+=p)flags[j]=1;
            }
        }
    });
    for(U side=0;side<n;++side){
        std::vector<U> live;
        for(U j=0;j<g.width;++j){
            bool hit=false;
            for(auto& flags:part)hit|=bool(flags[size_t(side)*g.width+j]);
            if(!hit)live.push_back(j);
        }
        require(g.survivors(bitmap.data()+size_t(side?o.rows-1:0)*g.stride)==live,"T25 independent endpoint audit");
    }
}
inline void select25(const Geometry& g,const Options& o,const Model& model,const Config& cfg,
                    Span25 plane,Prepared25& dest){
    auto start=Time::now();
    g.bounds(dest.frame.at,o.rows);
    auto top=rank(g,model,plane,o.rows,o.ppm,o.raw,o.workers,o.prefilter);
    require(top.size()>=retained(o),"T25 retained rows");
    top.resize(retained(o));
    dest.rank=ms(start);start=Time::now();
    const U pitch=g.bits/32u;
    dest.slots.resize(top.size());dest.bases.resize(size_t(pitch)*top.size());
    // A deterministic ordered sum preserves the T24 floating-point score.
    for(const auto& row:top){
        dest.probability+=row.quality.prob;
        dest.expected+=row.quality.tests;
        dest.live+=row.quality.live;
        dest.fp=(dest.fp^(dest.frame.at+row.row))*1099511628211ull;
        dest.fp=(dest.fp^row.quality.live)*1099511628211ull;
    }
    parallel((top.size()+127)/128,o.workers,[&](size_t block){
        const size_t limit=(std::min)(top.size(),(block+1)*128);
        for(size_t j=block*128;j<limit;++j){
            const auto& row=top[j];auto& slot=dest.slots[j];
            slot.index=dest.frame.at+row.row;
            slot.row.origin=g.row(slot.index)+g.parity;
            slot.row.width=g.width;
            const U* b=plane.data()+size_t(row.row)*g.stride;
            auto& v=slot.row.offsets;v.reserve(row.quality.live);
            for(U k=0;k<g.stride;++k){
                U bits=~b[k];
                while(bits){
                    U id=k*32+U(__builtin_ctz(bits));bits&=bits-1;
                    if(id<g.ranks)v.push_back(g.dx[id]);
                }
            }
            require(v.size()==row.quality.live,"T25 inconsistent live count");
            slot.reset(cfg);
            pack(slot.row.origin,dest.bases.data()+j*pitch,pitch);
        }
    });
    dest.stage=ms(start);
}

// Two recyclable bitmaps. A plane is exclusively free, writing, filled
// or being read. The ready queue contains at most two mature plans.
// No CUDA work is started for a plan after its slot has been handed off.
class Supply25 {
public:
    using Mark=std::function<void(Frame25&,U*)>;
    using Rank=std::function<void(Prepared25&,Span25)>;
private:
    const L plans,start;
    const U rows,limit;
    const size_t words;
    U* hosts[2]{};
    std::vector<U> fallback[2];
    Mark mark;Rank ranker;
    std::mutex lock;
    std::condition_variable cv;
    std::deque<U> free;
    std::deque<Frame25> filled;
    std::deque<Prepared25> ready;
    bool closed=false,finished=false;
    L marked=0,ranked=0;
    U peak=0;
    std::exception_ptr error;
    std::thread screen,judge;
    void fail(){
        std::lock_guard<std::mutex> l(lock);
        if(!error)error=std::current_exception();
        closed=true;cv.notify_all();
    }
    void produce()noexcept{
        try{
            for(L i=0;i<plans;++i){
                Frame25 f;f.ordinal=i;f.at=start+i*rows;
                {
                    std::unique_lock<std::mutex> l(lock);
                    cv.wait(l,[&]{return closed||!free.empty();});
                    if(closed)return;
                    f.slot=free.front();free.pop_front();
                }
                mark(f,hosts[f.slot]);
                {
                    std::lock_guard<std::mutex> l(lock);
                    if(closed)return;
                    ++marked;filled.push_back(f);
                }
                cv.notify_all();
            }
        }catch(...){fail();}
    }
    void grade()noexcept{
        try{
            for(L i=0;i<plans;++i){
                Prepared25 plan;
                {
                    std::unique_lock<std::mutex> l(lock);
                    cv.wait(l,[&]{return closed||(!filled.empty()&&ready.size()<limit);});
                    if(closed)return;
                    plan.frame=filled.front();filled.pop_front();
                }
                require(plan.frame.ordinal==i,"T25 plan order");
                ranker(plan,{hosts[plan.frame.slot],words});
                {
                    std::lock_guard<std::mutex> l(lock);
                    if(closed)return;
                    require(!plan.slots.empty(),"T25 empty admission");
                    free.push_back(plan.frame.slot);
                    ready.push_back(std::move(plan));++ranked;
                    peak=(std::max)(peak,U(ready.size()));
                }
                cv.notify_all();
            }
            {std::lock_guard<std::mutex> l(lock);finished=true;}
            cv.notify_all();
        }catch(...){fail();}
    }
public:
    Supply25(L count,L base,U height,size_t n,U* const* buffers,Mark m,Rank r,U cap=2):
        plans(count),start(base),rows(height),limit(cap),words(n),mark(std::move(m)),ranker(std::move(r)){
        require(plans&&rows&&words&&cap>=1&&cap<=2&&plans-1<=(UINT64_MAX-base)/rows,"T25 supply bounds");
        for(U k=0;k<2;++k){
            hosts[k]=buffers?buffers[k]:nullptr;
            if(!hosts[k]){fallback[k].resize(n);hosts[k]=fallback[k].data();}
            free.push_back(k);
        }
        require(hosts[0]!=hosts[1],"T25 aliased bitmaps");
        try{
            judge=std::thread([this]{grade();});
            screen=std::thread([this]{produce();});
        }catch(...){shutdown();throw;}
    }
    Supply25(const Supply25&)=delete;
    void shutdown()noexcept{
        {std::lock_guard<std::mutex> l(lock);closed=true;}
        cv.notify_all();
        if(screen.joinable())screen.join();
        if(judge.joinable())judge.join();
    }
    ~Supply25(){shutdown();}
    void check(){
        std::lock_guard<std::mutex> l(lock);
        if(error)std::rethrow_exception(error);
    }
    Snapshot25 snapshot(){
        std::lock_guard<std::mutex> l(lock);
        return {marked,ranked,U(ready.size()),peak,0};
    }
    // 1 returns a plan, 0 means no plan ready yet, -1 means end of input.
    int take(Prepared25& out,bool wait){
        std::unique_lock<std::mutex> l(lock);
        if(wait)cv.wait_for(l,std::chrono::milliseconds(25),[&]{return closed||finished||!ready.empty();});
        if(error)std::rethrow_exception(error);
        if(ready.empty())return closed||finished?-1:0;
        Prepared25 first=std::move(ready.front());ready.pop_front();
        l.unlock();cv.notify_all();out=std::move(first);return 1;
    }
};
}

