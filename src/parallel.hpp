// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <algorithm>
#include <atomic>
#include <exception>
#include <mutex>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
#include <barrier>
#include <thread>
#endif

namespace exact {
// A fixed team for Prim's repeated cut scans. A worker that uses the
// barrier must reach it the same number of times as every other worker.
template<class F>
void run_team(int count, F work) {
    if (count==1) { work(0,1,[]{}); return; }
    std::exception_ptr error;
    std::mutex lock;
    auto guarded=[&](int id,int size,auto sync){
        try { work(id,size,sync); }
        catch (...) {
            std::lock_guard<std::mutex> guard(lock);
            if (!error) error=std::current_exception();
        }
    };
#ifdef _OPENMP
    #pragma omp parallel num_threads(count)
    {
        guarded(omp_get_thread_num(),omp_get_num_threads(),[](){
            #pragma omp barrier
        });
    }
#else
    std::barrier<> phase(count);
    auto sync=[&](){ phase.arrive_and_wait(); };
    std::vector<std::thread> workers;
    workers.reserve(count-1);
    // Start together so a thread creation failure cannot strand a partial team.
    std::unique_lock<std::mutex> start(lock);
    bool cancelled=false;
    try {
        for (int id=1;id<count;++id) workers.emplace_back([&,id]{
            { std::lock_guard<std::mutex> gate(lock); if (cancelled) return; }
            guarded(id,count,sync);
        });
    } catch (...) {
        cancelled=true;
        start.unlock();
        for(auto& worker:workers) worker.join();
        throw;
    }
    start.unlock();
    guarded(0,count,sync);
    for(auto& worker:workers) worker.join();
#endif
    if(error) std::rethrow_exception(error);
}

// No barrier in the task body. Workers claim independent batches.
template<class F>
void parallel_jobs(int count,int jobs,F task) {
    if(!jobs) return;
    std::atomic<int> cursor{0};
    run_team(std::min(count,jobs),[&](int id,int,auto){
        for (;;) {
            const int i=cursor.fetch_add(1,std::memory_order_relaxed);
            if(i>=jobs) return;
            task(i,id);
        }
    });
}
} // namespace exact
