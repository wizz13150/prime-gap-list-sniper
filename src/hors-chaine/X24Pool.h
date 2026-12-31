#include <cstdlib>
#include <type_traits>
#include <cstring>
#pragma once
#include "X18Pool.h"

namespace x18 {
// Streaming wave of one, optionally widened for late rows. A stable slot owns each row until its final
// retirement. Two independent flights exchange only integer references.
// In dual mode one worker per handle runs the PRP. Only the owner
// mutates the row queue or hands records to the verifier.
struct Flight24 {
    std::vector<U> ids,offsets,words;
    std::vector<uint8_t> flags;
    explicit Flight24(U n,U pitch){
        ids.reserve(n);offsets.reserve(n);words.reserve(size_t(n)*pitch);flags.reserve(n);
    }
};
template<bool Overlap,class Submit,class Next,class Emit,class Progress>
Stats pooled(const Config& cfg,U pitch,U active,U grid,Submit submit,Next next,Emit emit,Progress progress){
    require(pitch>0&&pitch<=512&&active>0&&grid&&cfg.wave==1&&cfg.growth==1.&&cfg.max_batch>0&&
        cfg.max_batch<=32768&&cfg.rescue_ring&&cfg.workers&&cfg.reps>0,"T24 pipeline config");
    const U cap=cfg.max_batch;
    const U burst=cfg.burst27,fill=cfg.fill27;
    require(fill&&fill<=64&&cfg.flights27>=1&&cfg.flights27<=2,"T27 fill/flight bounds");
    require(burst>=1&&burst<=64,"T27 burst bound");
    // At P=1e9, two geometric lifetimes take about
    // 2 * 32 * pitch * ln(2) / (exp(gamma) * ln(P)) = 1.20 * pitch tests.
    // This is a latency heuristic only. Ring and endpoint decisions stay exact.
    const size_t mature27=(6u*pitch+4u)/5u;
    const char* tail_setting26=std::getenv("SNIPER_T26_TAIL");
    require(!tail_setting26||!*tail_setting26||!std::strcmp(tail_setting26,"0")||
            !std::strcmp(tail_setting26,"1"),"SNIPER_T26_TAIL");
    const bool merge_tail26=!tail_setting26||std::strcmp(tail_setting26,"0")!=0;

    Stats s;auto& out=s.outcome;
    std::vector<Slot> slots(active);
    std::vector<U> cache(size_t(active)*pitch);
    std::deque<U> ready;
    std::vector<U> free_ids,done;
    free_ids.reserve(active);done.reserve(cap*2);
    for(U i=active;i;i--)free_ids.push_back(i-1);
    Flight24 f0(cap,pitch),f1(cap,pitch);
    Flight24 *cur=&f0,*other=&f1;
    bool ended=false;
    // T28. Overshoot on a geometric lifetime is paid near the root.
    // Increase the quota as exp(age/(2*mean)), keeping late closures cheap
    // in flights. No scoring threshold can discard a positive result.
    const U ramp=cfg.priority28,focus=cfg.focus29;
    require(!focus||(Overlap&&ramp&&focus>=2&&focus<=9&&cfg.flights27==1&&fill==1&&grid==cap),"T29 focus config");
    // Match the inclusive radii in State::peek. The quota may cross several
    // rings. Recompute from the next useful offset, not the last launch tier.
    auto mature29=[&](U id){
        const auto& x=slots[id];const auto& v=x.v;
        if(!focus||v.l==v.r||v.limits.size()<focus-1)return false;
        U next=v.peek(x.row);
        return next!=absent&&State::dist(x.row,next)>v.limits[focus-2];
    };
    std::vector<uint8_t> tracked(focus?active:0,0);
    const double mean=cfg.mean28>0.?cfg.mean28:double(pitch)*32.*std::log(2.)/(1.781072417990198*std::log(1.e9));
    require(ramp<=250&&std::isfinite(mean)&&mean>0&&cfg.drain28<=2&&(!ramp||burst==1),"T28 schedule");
    // All priority decisions and STOP transitions are made by the row owner.
    bool draining=false;
    Time::time_point drain_start{};
    auto soft=[&](){
        if(!draining&&cfg.drain28&&cfg.requested28&&cfg.requested28()){
            draining=true;ended=true;drain_start=Time::now();
            out.cancelled=true;
        }
        return draining;
    };
    require(!cfg.lead28||(ramp&&cfg.period28>=cfg.lead28),"T28 lead domain");
    std::vector<uint8_t> heads(cfg.lead28?active:0,0);
    std::vector<uint8_t> drain_seen(cfg.drain28?active:0,0);
    std::deque<U> resume;
    auto is_mature=[&](const Slot& x){
        const auto& v=x.v;
        if(v.hit||v.tier>0||double(v.r-v.l)>=mean)return true;
        const U next=v.peek(x.row);
        return next==absent||(v.r>v.l&&State::dist(x.row,next)>v.limits.front());
    };
    auto retire28=[&](U id){
        if(draining&&drain_seen[id])++s.closed28;
        ++s.retired;free_ids.push_back(id);
    };
    auto verify28=[&](){
        if(draining)s.drain_ms28=ms(drain_start);
        if(focus)require(s.focus_tests29<=s.carry29&&s.carry29+s.fresh29==s.tested&&
            s.focus_rows29<=s.retired&&s.working_peak29<=active,"T29 focus accounting");
        require(s.mature28==s.closed28&&s.burst_waste27<=s.burst_extra27&&s.burst_extra27<=s.tested,
                "T28 incomplete mature drain or extra tests");
        require(s.inserted==s.retired+s.skipped28&&s.tested==out.ladder_tests+out.closure_tests&&
                out.dropped+out.passed+out.rescued+s.deferred30==s.retired&&free_ids.size()==active&&resume.empty(),
                "T28 row conservation");
    };
    // Index by tests already paid. Computing the ramp once avoids exp per row.
    std::vector<U> quotas;
    if(ramp){
        double q=mean*double(ramp)*.001;
        for(U age=0;age<1048577u&&q<cap;++age){
            quotas.push_back((std::max)(1u,U(q+.5)));
            q*=std::exp(.5/mean);
        }
    }

    auto feed=[&](bool may_block){
        if(soft())return;
        const auto t=Time::now();
        // In exclusive mode never acquire a row just to populate the pool.
        // Consume a new row only on demand, when filling unused grid space.
        while(!ended&&!free_ids.empty()&&(!focus||ready.empty())){
            U id=free_ids.back();
            auto& x=slots[id];
            U* target=cache.data()+size_t(id)*pitch;
            if constexpr(Overlap){
                // Only block when no other test can possibly make progress.
                const bool wait=may_block&&ready.empty()&&cur->ids.empty()&&other->ids.empty()&&done.empty();
                const int status=next(x,target,wait);
                if(status<0){ended=true;break;}
                if(!status)break;
            }else{
                if(!next(x)){ended=true;break;}
                x.reset(cfg);
                pack(x.row.origin,target,pitch);
            }
            free_ids.pop_back();
            if(cfg.lead28){
                heads[id]=uint8_t(s.inserted%cfg.period28<cfg.lead28);
                s.heads28+=heads[id];
            }
            if(focus)tracked[id]=0;
            ready.push_back(id);++s.inserted;
            s.working_peak29=(std::max)(s.working_peak29,s.inserted-s.retired-s.skipped28);
        }
        s.feed_ms+=ms(t);
    };
    auto prepare_next=[&](Flight24& f,U room){
        const auto before=Time::now();
        soft();
        f.ids.clear();f.offsets.clear();f.flags.clear();
        // Keep the large buffer live and overwrite every word before use.
        f.words.resize((ramp||draining?size_t(room):(std::min)(size_t(room),ready.size()*(std::max)(burst,fill)))*pitch);
        if(focus){
            // Preserve arrival order among all late windows. A mature row
            // which consumed the previous grid stays first until it closes.
            std::stable_partition(ready.begin(),ready.end(),mature29);
        }
        while(f.ids.size()<room){
            if(ready.empty()){
                if(!focus||draining||ended||free_ids.empty())break;
                feed(false);
                if(ready.empty())break;
            }
            const U id=ready.front();ready.pop_front();
            auto& slot=slots[id];auto& v=slot.v;
            const auto& row=slot.row;
            if(draining&&!drain_seen[id]){
                if(cfg.drain28==1&&!is_mature(slot)){
                    ++s.skipped28;free_ids.push_back(id);continue;
                }
                drain_seen[id]=1;++s.mature28;
            }
            U x=v.peek(row);
            if(x==absent){done.push_back(id);continue;}
            if(!v.hit){
                const U dist=State::dist(row,x);
                while(v.tier<v.limits.size()&&dist>v.limits[v.tier])++v.tier;
                require(v.tier<v.limits.size(),"T24 missing ring");
            }
            // One contiguous group per slot. The counters distinguish the
            // three mutually exclusive T27 triggers at dispatch time.
            const size_t age=v.r-v.l;
            if(v.hit)++s.hit28;
            else if(v.tier>=2)++s.passed_first28;
            else if(age>=mature27)++s.old_ready28;
            U quota=(burst>1&&(v.hit||v.tier>=2||v.r-v.l>=mature27))?burst:1;
            if(ramp){
                quota=age>=quotas.size()?cap:quotas[age];
                // Accelerate the top of each sorted plan while preserving
                // the test set for every other row, including asymmetric gaps.
                if(cfg.lead28&&heads[id])quota=(std::min)(cap,4u*quota);
            }
            // Offer unused slots to short cohorts only. Reserve one test
            // per remaining row whenever all those rows fit. Never leap rings.
            if(draining){
                // During drain, no row can be replaced. Bound wasted
                // launches even if only one survivor remains.
                const U left=room-U(f.ids.size()),rows=U(ready.size()+1);
                quota=(std::max)(quota,(left+rows-1)/rows);
            }
            if(fill>1){
                const U rest=U(ready.size()+1),space=room-U(f.ids.size());
                if(space>rest)quota=(std::max)(quota,(std::min)(fill,(space+rest-1)/rest));
            }
            const bool exclusive=focus&&mature29(id);
            if(exclusive){
                quota=room-U(f.ids.size());
                if(!tracked[id]){tracked[id]=1;++s.focus_rows29;}
            }
            const auto group_at=f.ids.size();
            do{
                if(x<=row.width/2)--v.l;else ++v.r;
                U* dst=f.words.data()+f.ids.size()*pitch;
                std::memcpy(dst,cache.data()+size_t(id)*pitch,sizeof(U)*pitch);
                L a=L(dst[0])+x;dst[0]=U(a);a>>=32;
                for(U k=1;a&&k<pitch;++k){a+=dst[k];dst[k]=U(a);a>>=32;}
                require(!a&&(dst[0]&1u),"T24 packed word carry");
                f.ids.push_back(id);f.offsets.push_back(x);
                if(!--quota||f.ids.size()==room)break;
                x=v.peek(row);
                // The first hit must keep its exact T26 rescue ring.
            }while(x!=absent&&(ramp||draining||v.hit||State::dist(row,x)<=v.limits[v.tier]));
            const L used=f.ids.size()-group_at;
            if(focus){
                if(!age)s.fresh29+=used;else s.carry29+=used;
                if(exclusive){
                    ++s.focus_groups29;s.focus_tests29+=used;
                    if(used==cap)++s.focus_full29;
                    require(f.ids.size()==room||v.peek(row)==absent,"T29 mature row bypassed");
                }
            }
            s.largest28=(std::max)(s.largest28,used);
        }
        f.words.resize(f.ids.size()*pitch);
        s.prepare_ms+=ms(before);
    };
    auto accept=[&](Flight24& f){
        const auto before=Time::now();
        const size_t n=f.ids.size();
        require(n==f.flags.size(),"T24 flag count");
        if(!(cfg.defer_below_merit>0)){
            std::vector<size_t> pos;
            for(size_t i=0;i<n;++i){
                require(f.flags[i]<=1,"T24 PRP flag");
                if(f.flags[i])pos.push_back(i);
            }
            parallel(pos.size(),cfg.workers,[&](size_t k){
                size_t i=pos[k];mpz_class x;
                mpz_import(x.get_mpz_t(),pitch,-1,4,0,0,f.words.data()+i*pitch);
                f.flags[i]=uint8_t(mpz_probab_prime_p(x.get_mpz_t(),cfg.reps));
            });
            out.host_tests+=pos.size();out.confirmations+=pos.size();
            for(auto i:pos)if(!f.flags[i])++out.pseudoprimes;
        }
        for(size_t i=0;i<n;){
            const U id=f.ids[i];
            auto& x=slots[id];auto& v=x.v;
            const size_t start=i;
            do{
                ++(v.hit?out.closure_tests:out.ladder_tests);
                const U off=f.offsets[i];
                const bool left=off<=x.row.width/2;
                const auto flag=f.flags[i++];
                require(flag<=(cfg.defer_below_merit>0?1:2),"T24 PRP flag");
                // The packed sequence is center-out on each side. Once that
                // side has a hit, only the other side can still matter. Count
                // discarded work even if negative, never overwrite a first hit.
                if(v.drop||(left?v.a:v.b)!=absent){++s.burst_waste27;continue;}
                if(!flag)continue;
                const int status=cfg.defer_below_merit>0?3:flag;
                if(!v.hit){
                    // A large group can cross more than one boundary. The
                    // earliest accepted flag owns its true inclusive ring.
                    const U dist=State::dist(x.row,off);
                    while(v.tier<v.limits.size()&&dist>v.limits[v.tier])++v.tier;
                    require(v.tier<v.limits.size(),"T28 invalid first hit");
                    v.hit=v.tier+1;
                    if(v.hit<cfg.rescue_ring){
                        if(status==3)++out.provisional_drops;
                        ++out.dropped;v.drop=true;
                    }
                }
                if(left){v.a=off;v.sa=status;}else{v.b=off;v.sb=status;}
            }while(i<n&&f.ids[i]==id);
            s.max_age28=(std::max)(s.max_age28,L(v.r-v.l));
            if(i-start>1){++s.burst_groups27;s.burst_extra27+=i-start-1;}
            if(v.drop||((v.a!=absent||v.l==0)&&(v.b!=absent||v.r==x.row.offsets.size())))done.push_back(id);
            else if(ramp)resume.push_back(id);
            else ready.push_back(id);
        }
        // Keep the relative order of the surviving prefix. Earlier groups
        // get the next flight before previously untouched rows.
        if(!resume.empty()){
            ready.insert(ready.begin(),resume.begin(),resume.end());resume.clear();
        }
        s.consume_ms+=ms(before);
    };
    auto flush=[&](){
        const auto t=Time::now();
        for(U id:done){
            auto& x=slots[id];
            if(!x.v.drop){
                if(cfg.post30){
                    // Exactly the same provisional filter as detail::finish.
                    // Neither an endpoint test nor an exterior walk runs here.
                    const State& v=x.v;
                    if(v.a!=absent&&v.b!=absent&&(v.sa==3||v.sb==3)&&
                       gap_merit(x.row.origin+v.a,x.row.origin+v.b)<cfg.defer_below_merit){
                        ++out.provisional_low;++out.dropped;
                    }else{
                        cfg.post30(x.index,x.row,v);++s.deferred30;
                    }
                }else{
                    finish(0,x.row,x.v,cfg,out);
                    if(!out.gaps.empty()){emit(x,out.gaps.back());out.gaps.clear();}
                }
            }
            retire28(id);
        }
        done.clear();
        s.finish_ms+=ms(t);
    };
    // Each lane owns its own CUDA arena, stream, pinned memory, and events.
    // The calling thread is the ONLY owner of rows, checks and statistics.
    // Retire in send order even when the second callback finishes first.
    if(cfg.flights27==2){
        if constexpr(!Overlap||!std::is_invocable_v<Submit&,const std::vector<U>&,U,std::vector<uint8_t>&,U,bool>){
            require(false,"T27 dual requires overlapping pipeline and lane callback");
        }else{
            require(active>=2*cap,"two batches required");
            Flight24* buf[2]={cur,other};
            std::future<Flight> jobs[2];
            U head=0,count=0;
            Producer lane[2]; // joined before jobs, buffers or references disappear
            try{
                for(;;){
                    poll(cfg);
                    while(count<2){
                        feed(count==0);
                        if(ready.empty())break;
                        // Avoid partitioning the last cohort into two subgrids.
                        if(count&&merge_tail26&&ended&&active-free_ids.size()<=cap)break;
                        const U i=(head+count)&1u;
                        auto& f=*buf[i];
                        prepare_next(f,cap);
                        if(!f.ids.empty()){
                            jobs[i]=lane[i].queue([&,i]{
                                auto& job=*buf[i];
                                submit(job.words,U(job.ids.size()),job.flags,i,false);
                                return Flight{};
                            });
                            ++count;
                        }
                        if(!done.empty())flush();
                    }
                    if(!count){
                        if(ended&&ready.empty())break;
                        continue;
                    }
                    auto& f=*buf[head];
                    const U n=U(f.ids.size());
                    const auto wait=Time::now();
                    jobs[head].get();s.exposed_ms+=ms(wait);
                    submit(f.words,n,f.flags,head,true);
                    ++s.calls;s.tested+=n;
                    s.physical+=(n+grid-1)/grid;s.full+=n/grid;
                    s.near_full+=n/grid+((n%grid)*100>=99*grid);
                    if(draining){s.drain_tests28+=n;++s.drain_calls28;}
                    out.tests+=n;++out.batches;
                    head^=1;--count;
                    accept(f);f.ids.clear();f.flags.clear();
                    flush();progress(s);
                }
                verify28();
            }catch(const Interrupted&){out.cancelled=true;}
            return s;
        }
    }

    if(ramp){
        // T27 prepared the next full flight before seeing any flags. At
        // 4608 bits that makes a late row wait at least two grid times.
        // Consume results immediately here. The sieve, ranking and host
        // recheck remain independent, but no second stale PRP packet exists.
        try{
            for(;;){
                poll(cfg);
                feed(ready.empty());
                if(ended&&ready.empty())break;
                if(ready.empty())continue;
                prepare_next(*cur,cap);
                const U n=U(cur->ids.size());
                if(n){
                    const auto before=Time::now();
                    submit(cur->words,n,cur->flags);
                    s.submit_ms+=ms(before);++s.calls;s.tested+=n;
                    s.physical+=(n+grid-1)/grid;s.full+=n/grid;
                    s.near_full+=n/grid+((n%grid)*100>=99*grid);
                    if(draining){s.drain_tests28+=n;++s.drain_calls28;}
                    out.tests+=n;++out.batches;
                    accept(*cur);cur->ids.clear();cur->flags.clear();
                }
                flush();progress(s);
            }
            verify28();
        }catch(const Interrupted&){out.cancelled=true;}
        return s;
    }

    // Declare last so task completion precedes every captured object's destruction.
    Producer producer;
    try{
        poll(cfg);feed(true);prepare_next(*cur,cap);
        for(;;){
            poll(cfg);

            // The final two independent flights can be combined as soon as
            // all live rows fit. Consume the completed flight synchronously
            // ONCE, append its next candidates to the not-yet-submitted flight,
            // Later bursts can expand. Limit the appended flight to free room,
            // leaving any untouched slots in FIFO order.
            if(merge_tail26 && ended && ready.empty() && !cur->ids.empty() &&
               !other->ids.empty() && cur->ids.size()+other->ids.size()<=cap){
                accept(*other);
                prepare_next(*other,cap-U(cur->ids.size()));
                require((burst>1||fill>1||ready.empty())&&cur->ids.size()+other->ids.size()<=cap,"T26 tail bound");
                cur->ids.insert(cur->ids.end(),other->ids.begin(),other->ids.end());
                cur->offsets.insert(cur->offsets.end(),other->offsets.begin(),other->offsets.end());
                cur->words.insert(cur->words.end(),other->words.begin(),other->words.end());
                other->ids.clear();other->offsets.clear();other->words.clear();
            }
            if(!cur->ids.empty()){
                // Advance the previous cohort while the current one is tested.
                auto pending=producer.queue([&,spare=other]{
                    accept(*spare);
                    if constexpr(Overlap){
                        // Fast drops require no GMP work. Retire on this worker,
                        // reuse the slot, and stage the next packet during submit.
                        size_t live=0;
                        for(U id:done){
                            if(slots[id].v.drop)retire28(id);
                            else done[live++]=id;
                        }
                        done.resize(live);
                        if(!ended&&!free_ids.empty())feed(false);
                    }
                    prepare_next(*spare,cap);return Flight{};
                });
                const auto before=Time::now();
                const U n=U(cur->ids.size());
                try{submit(cur->words,n,cur->flags);}catch(...){pending.wait();throw;}
                s.submit_ms+=ms(before);++s.calls;s.tested+=n;
                s.physical+=(n+grid-1)/grid;s.full+=n/grid;
                s.near_full+=n/grid+((n%grid)*100>=99*grid);
                const auto wait=Time::now();pending.get();s.exposed_ms+=ms(wait);
                if(draining){s.drain_tests28+=n;++s.drain_calls28;}
                out.tests+=n;++out.batches;
                std::swap(cur,other);
            }else{
                // Tail with fewer than two flights, including rows with no survivors.
                accept(*other);other->ids.clear();other->flags.clear();
                prepare_next(*cur,cap);
            }
            flush();progress(s);poll(cfg);
            if(!ended&&!free_ids.empty()&&
               (!Overlap||(cur->ids.empty()&&other->ids.empty()&&ready.empty())))feed(true);
            if(cur->ids.empty()&&!ready.empty())prepare_next(*cur,cap);
            if(cur->ids.empty()&&other->ids.empty()&&ready.empty()&&done.empty()&&ended)break;
        }
        verify28();
    }catch(const Interrupted&){out.cancelled=true;}
    return s;
}

template<class Submit,class Next,class Emit,class Progress>
Stats pipeline24(const Config& cfg,U pitch,U active,U grid,Submit submit,Next next,Emit emit,Progress progress){
    return pooled<false>(cfg,pitch,active,grid,submit,next,emit,progress);
}
template<class Submit,class Next,class Emit,class Progress>
Stats pipeline25(const Config& cfg,U pitch,U active,U grid,Submit submit,Next next,Emit emit,Progress progress){
    return pooled<true>(cfg,pitch,active,grid,submit,next,emit,progress);
}
}
