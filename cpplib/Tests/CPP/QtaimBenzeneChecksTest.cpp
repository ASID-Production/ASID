// SPDX-License-Identifier: Apache-2.0
#include "gtest/gtest.h"
#include "../../src/Classes/QtaimInitialization.h"

namespace {
using namespace cpplib;
using namespace cpplib::qtaim;
using Cell=geometry::Cell<double>;
using Point=SurfacePoint;
struct BenzeneModel {
    Cell cell{7.243,9.310,6.756,90,90,90};
    std::vector<Point> atoms;
    std::vector<uint32_t> elements;
    BenzeneModel() {
        // Exact asymmetric unit and eight operations from MainTest.cpp,
        // CreateClusterTest.Benzene; expand to the full 4 C6H6 unit cell.
        const std::array<Point,6> asymmetric{{{-.06070,.13930,-.00690},{-.13770,.04470,.12600},
            {.07700,.09580,-.13250},{-.10460,.25020,-.01230},{-.24580,.07810,.22410},{.13710,.16810,-.23600}}};
        const std::array<const char*,8> operations{{"x,y,z","-x+1/2,-y,z+1/2","-x,y+1/2,-z+1/2",
            "x+1/2,-y+1/2,-z","-x,-y,-z","x+1/2,y,-z+1/2","x,-y+1/2,z+1/2","-x+1/2,y+1/2,z"}};
        for(const auto operation:operations)for(size_t i=0;i<asymmetric.size();++i) {
            auto point=geometry::Symm<double>(operation).GenSymm(asymmetric[i]);
            for(size_t k=0;k<3;++k)point[k]-=std::floor(point[k]);
            bool duplicate=false;for(const auto& existing:atoms) {
                auto delta=point-existing;for(size_t k=0;k<3;++k)delta[k]-=std::round(delta[k]);
                if((cell.fracToCart()*delta).r()<1e-7){duplicate=true;break;}
            }
            if(!duplicate){atoms.push_back(point);elements.push_back(i<3?6:1);}
        }
    }
    SurfaceState mesh() const {
        voronoi::VoronoiPipeline pipeline;
        pipeline.build(atoms,cell,12.,true);
        SamplingConfig config;config.bulk_spacing=1.5;
        std::vector<size_t> ids(atoms.size());for(size_t i=0;i<ids.size();++i)ids[i]=i;
        return initializeSurface(pipeline.context,cell,ids,config,1);
    }
};
}

TEST(QtaimBenzeneVoronoiTest, MidpointPlanesCloseAllElementPairsWithAndWithoutEarlyStopping) {
    const BenzeneModel model;
    for(size_t variant=0;variant<3;++variant) {
        voronoi::VoronoiPipeline pipeline;pipeline.config.validate_partition=true;
        pipeline.config.early_stopping=variant==0;const double cutoff=variant==2?18.:12.;
        pipeline.build(model.atoms,model.cell,cutoff,true);
        const auto report=pipeline.validatePartition();ASSERT_TRUE(report.ok());
        EXPECT_NEAR(report.volume,455.57282148,1e-7);
        size_t mixed=0;
        const auto& shifts=pipeline.context.spatial_grid().geometry().shift_cart;
        for(size_t i=0;i<model.atoms.size();++i) {
            const auto& cell=pipeline.cell(i);
            for(size_t f=0;f<cell.topo.face.size();++f) {
                const auto& face=cell.topo.face.data()[f];ASSERT_EQ(face._pad&1,0);
                const auto a=model.cell.fracToCart()*model.atoms[i];
                const auto b=model.cell.fracToCart()*model.atoms[face.other_cell]+shifts[face.other_shift.get_code()];
                const auto n=b-a,mid=(a+b)*.5;
                mixed+=model.elements[i]!=model.elements[face.other_cell];
                auto h=face.first_edge_id;
                do {
                    const auto& edge=cell.topo.edge.get_by_id(h);
                    const auto p=cell.topo.vert.get_by_id(edge.origin_vertex_id).pos;
                    EXPECT_NEAR(Point::Scalar(n,p-mid)/n.r(),0,1e-7);
                    h=edge.next_edge_id;
                }while(h!=face.first_edge_id);
            }
        }
        EXPECT_GT(mixed,0u);
        std::vector<size_t> ids(model.atoms.size());for(size_t i=0;i<ids.size();++i)ids[i]=i;
        SamplingConfig config;config.bulk_spacing=1.5;
        const auto mesh=initializeSurface(pipeline.context,model.cell,ids,config);
        const auto mesh_report=validateInitialMesh(mesh);EXPECT_TRUE(mesh_report.ok());
    }
}

TEST(QtaimBenzeneVoronoiTest, RegularGridPreservesBenzenePartition) {
    const BenzeneModel model;voronoi::VoronoiPipeline pipeline;pipeline.build(model.atoms,model.cell,12.,true);
    SamplingConfig config;config.bulk_spacing=1.5;config.method=InitialMeshingMethod::RegularGrid;
    std::vector<size_t> ids(model.atoms.size());std::iota(ids.begin(),ids.end(),0);
    const auto mesh=initializeSurface(pipeline.context,model.cell,ids,config);const auto report=validateInitialMesh(mesh);
    EXPECT_TRUE(report.ok());EXPECT_GT(report.minimum_quality,0);RecordProperty("vertices",mesh.geometry().size());RecordProperty("triangles",mesh.topology()->triangles.size());
}
