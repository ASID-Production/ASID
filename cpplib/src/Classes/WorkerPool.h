// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <exception>
#include <limits>
#include <map>
#include <memory>
#include <memory_resource>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

namespace cpplib::voronoi {

struct WorkerMemoryConfig {
    size_t first_block_bytes=64*1024;
    size_t max_bytes_per_worker=64*1024*1024;
};
struct WorkerMemoryStats {
    size_t worker=0;
    bool active=false;
    size_t phase_peak_bytes=0; // Arena bytes consumed, including alignment/pool overhead.
    size_t phase_peak_live_bytes=0; // Client allocations that have not yet been deallocated.
    size_t allocation_requests=0, phase_growths=0, retained_bytes=0;
    size_t lifetime_peak_bytes=0, total_growths=0;
};
struct StageMemoryStats {
    size_t calls=0, maximum_active_workers=0, peak_bytes_per_worker=0;
    size_t peak_live_bytes_per_worker=0, growths=0;
};
struct PoolMemoryReport {
    std::string phase;
    std::vector<WorkerMemoryStats> workers;
    std::map<std::string,StageMemoryStats> stages;
    size_t retained_bytes=0, peak_bytes_per_worker=0;
    // Observed peak + 25%, rounded to 64 KiB; not a bound on unseen inputs.
    size_t suggested_bytes_per_worker=0, suggested_total_bytes=0;
};

// One resource per worker. Blocks survive phase resets; pool_resource reuses
// deallocated small objects within a phase. No resource is shared by workers.
class WorkerWorkspace final : public std::pmr::memory_resource {
    class Blocks final : public std::pmr::memory_resource {
        struct Block {std::unique_ptr<std::byte[]> data;size_t size,used=0;};
        WorkerMemoryConfig config_;
        std::vector<Block> blocks_;
        struct FreeBlock {void* pointer;size_t bytes,alignment;};
        std::vector<FreeBlock> free_;
        size_t current_=0;
        void* do_allocate(size_t bytes,size_t alignment) override {
            bytes=std::max(bytes,size_t{1});
            for(size_t i=0;i<free_.size();++i) if(free_[i].bytes==bytes && free_[i].alignment==alignment) {
                void* p=free_[i].pointer;free_[i]=free_.back();free_.pop_back();return p;
            }
            for(size_t i=current_;i<blocks_.size();++i) {
                auto& b=blocks_[i];void* p=b.data.get()+b.used;size_t room=b.size-b.used;
                if(std::align(alignment,bytes,p,room)) {
                    const size_t end=static_cast<std::byte*>(p)-b.data.get()+bytes;
                    consumed+=end-b.used;b.used=end;current_=i;return p;
                }
            }
            if(bytes>std::numeric_limits<size_t>::max()-(alignment-1)) throw std::bad_alloc();
            const size_t need=bytes+alignment-1;
            const size_t left=config_.max_bytes_per_worker-retained;
            if(need>left) throw std::bad_alloc();
            const size_t previous=blocks_.empty()?0:blocks_.back().size;
            const size_t growth=previous>config_.max_bytes_per_worker/2 ? config_.max_bytes_per_worker : previous*2;
            const size_t size=std::min(left,std::max({need,config_.first_block_bytes,growth}));
            blocks_.push_back({std::make_unique<std::byte[]>(size),size,0});
            retained+=size;++growths;++total_growths;current_=blocks_.size()-1;
            return do_allocate(bytes,alignment);
        }
        void do_deallocate(void* p,size_t bytes,size_t alignment) override {
            // Metadata capacity also persists across phases. A failed cache
            // insertion merely defers reuse to reset; deallocation never throws.
            try {free_.push_back({p,std::max(bytes,size_t{1}),alignment});} catch(...) {}
        }
        bool do_is_equal(const std::pmr::memory_resource& other) const noexcept override {return this==&other;}
    public:
        size_t consumed=0,retained=0,growths=0,total_growths=0;
        explicit Blocks(WorkerMemoryConfig config):config_(config) {}
        void reset() noexcept {free_.clear();for(auto& b:blocks_)b.used=0;current_=0;consumed=0;growths=0;}
        void release() noexcept {blocks_.clear();retained=0;reset();}
    } blocks_;
    std::optional<std::pmr::unsynchronized_pool_resource> recycling_;
    size_t live_=0,peak_live_=0,requests_=0,lifetime_peak_=0;
    void* do_allocate(size_t bytes,size_t alignment) override {
        if(!recycling_) throw std::logic_error("WorkerPool: memory used outside a phase");
        void* p=recycling_->allocate(bytes,alignment);
        live_+=bytes;peak_live_=std::max(peak_live_,live_);++requests_;return p;
    }
    void do_deallocate(void* p,size_t bytes,size_t alignment) override {
        recycling_->deallocate(p,bytes,alignment);live_-=bytes;
    }
    bool do_is_equal(const std::pmr::memory_resource& other) const noexcept override {return this==&other;}
public:
    explicit WorkerWorkspace(WorkerMemoryConfig config):blocks_(config) {}
    void begin() {
        if(recycling_ || live_) throw std::logic_error("WorkerPool: workspace still in use");
        blocks_.reset();requests_=peak_live_=0;
        recycling_.emplace(std::pmr::pool_options{16,4096},&blocks_);
    }
    WorkerMemoryStats finish(size_t worker) noexcept {
        // All clients MUST be destroyed before finish, including on failure.
        recycling_.reset();
        lifetime_peak_=std::max(lifetime_peak_,blocks_.consumed);
        return {worker,true,blocks_.consumed,peak_live_,requests_,blocks_.growths,blocks_.retained,lifetime_peak_,blocks_.total_growths};
    }
    bool empty() const noexcept {return live_==0;}
    size_t retained() const noexcept {return blocks_.retained;}
    size_t peak() const noexcept {return lifetime_peak_;}
    size_t growths() const noexcept {return blocks_.total_growths;}
    void release() {
        if(recycling_ || live_) throw std::logic_error("WorkerPool: cannot release a live workspace");
        blocks_.release();
    }
};

struct WorkerContext {
    size_t index;
    std::pmr::memory_resource* memory; // Temporary phase data only; never output storage.
};

class WorkerPool {
    static constexpr size_t kMinParallelWork=64;
    size_t n_threads_;
    mutable std::mutex submission_,control_;
    mutable std::condition_variable ready_,done_;
    mutable bool stopping_=false;
    mutable uint64_t generation_=0;
    mutable size_t pending_=0;
    mutable size_t active_workers_=0;
    mutable void* job_=nullptr;
    mutable void (*execute_)(void*,size_t)=nullptr;
    mutable std::vector<std::unique_ptr<WorkerWorkspace>> workspaces_;
    mutable std::vector<void*> scratch_;
    mutable PoolMemoryReport report_;
    std::vector<std::jthread> threads_;
    inline static thread_local const WorkerPool* active_pool_=nullptr;
    struct ActiveGuard {
        const WorkerPool* previous=active_pool_;
        explicit ActiveGuard(const WorkerPool* pool) {active_pool_=pool;}
        ~ActiveGuard() {active_pool_=previous;}
    };
    void workerLoop(size_t index) const noexcept {
        uint64_t seen=0;std::unique_lock lock(control_);
        for(;;) {
            ready_.wait(lock,[&]{return stopping_ || generation_!=seen;});
            if(stopping_) return;
            seen=generation_;
            if(index>=active_workers_) continue;
            auto fn=execute_;void* context=job_;lock.unlock();
            {ActiveGuard guard(this);fn(context,index);}
            lock.lock();if(--pending_==0) done_.notify_one();
        }
    }
    void stop() noexcept {
        {std::lock_guard lock(control_);stopping_=true;}
        ready_.notify_all();threads_.clear();
    }
    void checkExternal() const {
        if(active_pool_) throw std::logic_error("WorkerPool: nested execution or pool inspection inside a phase is not supported");
    }
    void record(size_t active,std::string_view phase) const {
        report_.phase=phase;report_.retained_bytes=report_.peak_bytes_per_worker=0;
        auto& stage=report_.stages[std::string(phase)];++stage.calls;
        stage.maximum_active_workers=std::max(stage.maximum_active_workers,active);
        for(size_t i=0;i<n_threads_;++i) {
            auto& r=report_.workers[i];
            if(i>=active) r={i,false,0,0,0,0,workspaces_[i]->retained(),workspaces_[i]->peak(),workspaces_[i]->growths()};
            else {
                stage.peak_bytes_per_worker=std::max(stage.peak_bytes_per_worker,r.phase_peak_bytes);
                stage.peak_live_bytes_per_worker=std::max(stage.peak_live_bytes_per_worker,r.phase_peak_live_bytes);
                stage.growths+=r.phase_growths;
            }
            report_.retained_bytes+=r.retained_bytes;
            report_.peak_bytes_per_worker=std::max(report_.peak_bytes_per_worker,r.lifetime_peak_bytes);
        }
        const size_t peak=report_.peak_bytes_per_worker,unit=64*1024;
        const size_t maximum=std::numeric_limits<size_t>::max();
        const size_t headroom=peak>maximum-peak/4 ? maximum : peak+peak/4;
        report_.suggested_bytes_per_worker=headroom>maximum-(unit-1)?maximum:((headroom+unit-1)/unit)*unit;
        report_.suggested_total_bytes=report_.suggested_bytes_per_worker>maximum/n_threads_ ? maximum : report_.suggested_bytes_per_worker*n_threads_;
    }
public:
    explicit WorkerPool(size_t threads=0,WorkerMemoryConfig config={})
        :n_threads_(threads?threads:std::max<size_t>(1,std::thread::hardware_concurrency())) {
        if(!config.first_block_bytes || config.max_bytes_per_worker<config.first_block_bytes)
            throw std::invalid_argument("WorkerPool: invalid workspace limits");
        scratch_.resize(n_threads_);report_.workers.resize(n_threads_);workspaces_.reserve(n_threads_);
        for(size_t i=0;i<n_threads_;++i) {
            workspaces_.push_back(std::make_unique<WorkerWorkspace>(config));report_.workers[i].worker=i;
        }
        threads_.reserve(n_threads_);
        try {for(size_t i=0;i<n_threads_;++i) threads_.emplace_back([this,i]{workerLoop(i);});}
        catch(...) {stop();throw;}
    }
    ~WorkerPool() {stop();}
    WorkerPool(const WorkerPool&)=delete;
    WorkerPool& operator=(const WorkerPool&)=delete;
    WorkerPool(WorkerPool&&)=delete;
    WorkerPool& operator=(WorkerPool&&)=delete;
    size_t size() const noexcept {return n_threads_;}
    PoolMemoryReport memoryReport() const {checkExternal();std::lock_guard lock(submission_);return report_;}
    void releaseMemory() const {
        checkExternal();std::lock_guard lock(submission_);
        for(auto& w:workspaces_) w->release();
        report_.retained_bytes=0;for(auto& w:report_.workers) w.retained_bytes=0;
    }

    // Init remains sequential and index-ordered, preserving existing callers.
    // An optional WorkerContext argument enables PMR scratch allocation.
    template<class Scratch,bool CoarseTasks=false,class Init,class Fn>
    void parallel_for(size_t n,const Init& init,const Fn& fn,std::string_view phase="parallel_for") const {
        checkExternal();if(!n) return;
        std::lock_guard submit(submission_);ActiveGuard active_guard(this);
        const size_t active=CoarseTasks?std::min(n,n_threads_):
            (n_threads_<=1 || n<kMinParallelWork ? 1:n_threads_);
        size_t begun=0,constructed=0;std::exception_ptr failure;
        struct Job {
            const WorkerPool* pool;const Fn& fn;size_t count;
            std::atomic<size_t> next{0};std::atomic<bool> cancel{false};
            std::mutex error_mutex;std::exception_ptr error;
            void run(size_t worker) noexcept {
                try {
                    auto& local=*static_cast<Scratch*>(pool->scratch_[worker]);
                    while(!cancel.load(std::memory_order_relaxed)) {
                        const auto i=next.fetch_add(1,std::memory_order_relaxed);if(i>=count) break;
                        fn(i,local);
                    }
                } catch(...) {
                    cancel.store(true,std::memory_order_relaxed);std::lock_guard lock(error_mutex);
                    if(!error) error=std::current_exception();
                }
            }
        } job{this,fn,n};
        try {
            for(size_t i=0;i<active;++i) {
                auto& memory=*workspaces_[i];++begun;memory.begin();
                void* address=memory.allocate(sizeof(Scratch),alignof(Scratch));
                WorkerContext context{i,&memory};
                try {
                    if constexpr(std::is_invocable_v<const Init&,WorkerContext&>)
                        scratch_[i]=::new(address) Scratch(init(context));
                    else scratch_[i]=::new(address) Scratch(init());
                } catch(...) {memory.deallocate(address,sizeof(Scratch),alignof(Scratch));throw;}
                ++constructed;
            }
            if(active==1) job.run(0);
            else {
                std::unique_lock lock(control_);
                job_=&job;execute_=[](void* p,size_t worker){static_cast<Job*>(p)->run(worker);};
                pending_=active_workers_=active;++generation_;ready_.notify_all();
                done_.wait(lock,[&]{return pending_==0;});job_=nullptr;execute_=nullptr;active_workers_=0;
            }
            failure=job.error;
        } catch(...) {failure=std::current_exception();}
        for(size_t i=0;i<constructed;++i) {
            std::destroy_at(static_cast<Scratch*>(scratch_[i]));
            workspaces_[i]->deallocate(scratch_[i],sizeof(Scratch),alignof(Scratch));scratch_[i]=nullptr;
        }
        bool escaped=false;
        for(size_t i=0;i<begun;++i) {
            escaped=escaped || !workspaces_[i]->empty();
            report_.workers[i]=workspaces_[i]->finish(i);
        }
        record(begun,phase);
        if(failure) std::rethrow_exception(failure);
        if(escaped) throw std::logic_error("WorkerPool: temporary memory escaped its phase");
    }
};
} // namespace cpplib::voronoi
