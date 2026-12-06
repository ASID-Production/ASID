// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/WorkerPool.h"
#include "../../src/Classes/Voronoi.h"
#include "../../src/Classes/QtaimInitialization.h"

#include <barrier>
#include <chrono>
#include <future>

namespace {
using namespace cpplib::voronoi;
struct Scratch {
    size_t worker;std::pmr::vector<double> values;
    explicit Scratch(WorkerContext& c):worker(c.index),values(c.memory) {}
};
}

TEST(WorkerPoolTest, PersistentThreadsKeepIdentitiesAcrossPhases) {
    WorkerPool pool(4);std::vector<std::thread::id> first(4),second(4);
    auto run=[&](std::vector<std::thread::id>& ids) {
        std::barrier rendezvous(4);std::array<bool,4> entered{};
        pool.parallel_for<Scratch>(64,[](WorkerContext& c){return Scratch(c);},[&](size_t,Scratch& scratch) {
            const auto i=scratch.worker;
            if(!entered[i]) {entered[i]=true;ids[i]=std::this_thread::get_id();rendezvous.arrive_and_wait();}
        },"identity");
    };
    run(first);run(second);
    EXPECT_EQ(first,second);
    for(size_t i=0;i<4;++i) {
        EXPECT_NE(first[i],std::thread::id{});EXPECT_NE(first[i],std::this_thread::get_id());
        for(size_t j=0;j<i;++j) EXPECT_NE(first[i],first[j]);
    }
}

TEST(WorkerPoolTest, ReusesMemoryAcrossTypesAndReportsObservedBudget) {
    WorkerPool pool(1);
    auto run=[&] {
        pool.parallel_for<Scratch>(100,[](WorkerContext& c){return Scratch(c);},[](size_t i,Scratch& s) {
            s.values.resize(10000);s.values[i]=double(i);
        },"vectors");
    };
    run();const auto cold=pool.memoryReport();
    run();const auto warm=pool.memoryReport();
    ASSERT_EQ(warm.workers.size(),1u);
    EXPECT_GT(cold.workers[0].phase_growths,0u);EXPECT_EQ(warm.workers[0].phase_growths,0u);
    EXPECT_GE(warm.workers[0].phase_peak_live_bytes,10000*sizeof(double));
    EXPECT_EQ(cold.retained_bytes,warm.retained_bytes);
    EXPECT_GE(warm.suggested_bytes_per_worker,warm.peak_bytes_per_worker);
    EXPECT_EQ(warm.suggested_total_bytes,warm.suggested_bytes_per_worker);
    struct Integers {std::pmr::vector<uint64_t> values;};
    pool.parallel_for<Integers>(4,[](WorkerContext& c){return Integers{std::pmr::vector<uint64_t>{c.memory}};},[](size_t,Integers& s){s.values.resize(10000);},"integers");
    const auto changed=pool.memoryReport();
    EXPECT_EQ(changed.workers[0].phase_growths,0u);
    EXPECT_EQ(changed.stages.at("vectors").calls,2u);
    EXPECT_EQ(changed.stages.at("integers").calls,1u);
    pool.releaseMemory();EXPECT_EQ(pool.memoryReport().retained_bytes,0u);
    run();EXPECT_GT(pool.memoryReport().workers[0].phase_growths,0u);
}

TEST(WorkerPoolTest, ExceptionsDestroyScratchAndPoolRemainsUsable) {
    WorkerPool pool(4);std::atomic<size_t> living{0};
    struct Tracked {
        std::atomic<size_t>* living;std::pmr::vector<int> data;
        Tracked(std::atomic<size_t>& n,std::pmr::memory_resource* r):living(&n),data(r) {++*living;data.resize(1000);}
        Tracked(const Tracked&)=delete;Tracked(Tracked&&)=delete;
        ~Tracked() {--*living;}
    };
    EXPECT_THROW(pool.parallel_for<Tracked>(100,[&](WorkerContext& c){return Tracked(living,c.memory);},[](size_t i,Tracked&){if(i==3) throw std::runtime_error("expected");}),std::runtime_error);
    EXPECT_EQ(living,0u);
    size_t initialized=0;
    EXPECT_THROW(pool.parallel_for<Tracked>(100,[&](WorkerContext& c)->Tracked {
        if(++initialized==3) throw std::invalid_argument("init");return Tracked(living,c.memory);
    },[](size_t,Tracked&){}),std::invalid_argument);
    EXPECT_EQ(living,0u);
    std::atomic<size_t> completed{0};
    pool.parallel_for<int>(100,[]{return 0;},[&](size_t,int&){++completed;});EXPECT_EQ(completed,100u);
}

TEST(WorkerPoolTest, EmptySerialLegacyAndConcurrentSubmissionsAreSafe) {
    WorkerPool pool(4);size_t initializers=0;
    pool.parallel_for<int>(0,[&]{++initializers;return 0;},[](size_t,int&){});EXPECT_EQ(initializers,0u);
    std::thread::id actual;
    pool.parallel_for<int>(3,[]{return 0;},[&](size_t,int&){actual=std::this_thread::get_id();});
    EXPECT_EQ(actual,std::this_thread::get_id());
    std::atomic<size_t> completed{0};
    auto run=[&]{pool.parallel_for<int>(1000,[]{return 0;},[&](size_t,int&){++completed;});};
    auto first=std::async(std::launch::async,run),second=std::async(std::launch::async,run);
    first.get();second.get();EXPECT_EQ(completed,2000u);
    EXPECT_THROW(pool.parallel_for<int>(100,[]{return 0;},[&](size_t,int&){pool.parallel_for<int>(1,[]{return 0;},[](size_t,int&){});}),std::logic_error);
    EXPECT_THROW(pool.parallel_for<int>(1,[&]{pool.releaseMemory();return 0;},[](size_t,int&){}),std::logic_error);
    run();EXPECT_EQ(completed,3000u);
}

TEST(WorkerPoolTest, CoarseWorkOnlyUsesWorkersWithScratch) {
    WorkerPool pool(4);
    for (size_t count : {2u, 3u, 4u, 2u, 1u}) {
        std::vector<size_t> assigned(count, pool.size());
        pool.parallel_for<Scratch,true>(count, [](WorkerContext& c) { return Scratch(c); },
            [&](size_t i, Scratch& scratch) { assigned[i] = scratch.worker; }, "coarse");
        for (auto worker : assigned) EXPECT_LT(worker, count);
    }
}

TEST(WorkerPoolTest, AlignmentMemoryLimitsAndDestructionAreHandled) {
    struct alignas(256) Aligned {double values[32];};
    WorkerPool pool(2,{4096,1024*1024});
    struct S {std::pmr::vector<Aligned> data;};
    pool.parallel_for<S>(64,[](WorkerContext& c){return S{std::pmr::vector<Aligned>{c.memory}};},[](size_t,S& s) {
        s.data.resize(10);EXPECT_EQ(reinterpret_cast<uintptr_t>(s.data.data())%alignof(Aligned),0u);
    });
    EXPECT_THROW(pool.parallel_for<S>(64,[](WorkerContext& c){return S{std::pmr::vector<Aligned>{c.memory}};},[](size_t,S& s){s.data.resize(100000);}),std::bad_alloc);
    pool.parallel_for<int>(100,[]{return 1;},[](size_t,int&){});
    for(const auto& r:pool.memoryReport().workers) EXPECT_LE(r.retained_bytes,1024*1024u);
    EXPECT_THROW((WorkerPool(2,{0,100})),std::invalid_argument);
    // Idle workers must be woken and joined by destruction, including unused pools.
    for(int i=0;i<5;++i) {WorkerPool idle(2);}
}

TEST(WorkerPoolTest, RealStagesUseOneWorkspaceAndWarmVoronoiAvoidsGrowth) {
    using namespace cpplib;
    WorkerPool pool(4);VoronoiPipeline v;v.pool=&pool;
    const geometry::Cell<double> cell(6,6,6,90,90,90);
    std::vector<PointType> points;std::vector<qtaim::StableAtomId> ids;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<3;++k) {
        ids.push_back(points.size());points.push_back({(i+.25)/3,(j+.25)/3,(k+.25)/3});
    }
    v.build(points,cell,4.,true);const auto cold=pool.memoryReport();
    v.build(points,cell,4.,true);const auto warm=pool.memoryReport();
    for(size_t i=0;i<pool.size();++i) EXPECT_EQ(cold.workers[i].total_growths,warm.workers[i].total_growths);
    auto before=pool.memoryReport();EXPECT_GT(before.stages.at("voronoi.cells").peak_live_bytes_per_worker,1000u);
    qtaim::SamplingConfig config;config.bulk_spacing=.8;
    auto state=qtaim::initializeSurface(v.context,cell,ids,config,0,&pool);
    EXPECT_TRUE(qtaim::validateInitialMesh(state).ok());
    const auto after=pool.memoryReport();
    // The regular-grid builder needs only a small PMR bookkeeping record;
    // workspace reuse must not impose the old builder's allocation volume.
    EXPECT_GT(after.stages.at("qtaim.faces").peak_live_bytes_per_worker,0u);
    auto repeated=qtaim::initializeSurface(v.context,cell,ids,config,0,&pool);
    EXPECT_TRUE(qtaim::validateInitialMesh(repeated).ok());
    const auto face_warm=pool.memoryReport();
    for(size_t i=0;i<pool.size();++i)EXPECT_EQ(after.workers[i].total_growths,face_warm.workers[i].total_growths);
    EXPECT_GT(after.suggested_bytes_per_worker,0u);
    pool.releaseMemory();
    EXPECT_TRUE(qtaim::validateInitialMesh(state).ok());
    EXPECT_TRUE(v.validatePartition().ok());
    RecordProperty("observed_peak_bytes_per_worker",after.peak_bytes_per_worker);
    RecordProperty("retained_bytes_all_workers",after.retained_bytes);
    RecordProperty("suggested_bytes_per_worker",after.suggested_bytes_per_worker);
}

TEST(WorkerPoolTest, OneHundredThousandLocalJobsDoNotIncreaseWorkspaceSize) {
    WorkerPool pool(1);
    auto run=[&](size_t n) {
        pool.parallel_for<Scratch>(n,[](WorkerContext& c){return Scratch(c);},[](size_t i,Scratch& scratch) {
            scratch.values.resize(1024);scratch.values[i%1024]=double(i);
        },"local.jobs");return pool.memoryReport();
    };
    const auto small=run(100),large=run(100000);
    EXPECT_EQ(small.workers[0].phase_peak_bytes,large.workers[0].phase_peak_bytes);
    EXPECT_EQ(small.workers[0].allocation_requests,large.workers[0].allocation_requests);
    EXPECT_EQ(large.workers[0].phase_growths,0u);
}

TEST(WorkerPoolTest, WorkspaceFailurePreventsPublishingPartialVoronoiAndCanRecover) {
    const UnitCell cell(2,2,2,90,90,90);const std::vector<PointType> points{{.5,.5,.5}};
    VoronoiPipeline v;v.build(points,cell,3.5,true);
    WorkerPool limited(2,{64,64});v.pool=&limited;
    EXPECT_THROW(v.build(points,cell,3.5,true),std::bad_alloc);
    EXPECT_THROW(v.fuse(),std::logic_error);
    v.pool=nullptr;v.build(points,cell,3.5,true);
    EXPECT_TRUE(v.validatePartition().ok());EXPECT_NO_THROW(v.fuse());
}
