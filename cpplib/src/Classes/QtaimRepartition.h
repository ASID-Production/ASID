// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "QtaimSharedStage.h"
#include "QtaimFaceQem.h"
#include <numeric>

namespace cpplib::qtaim {
namespace repartition_detail {
using namespace short_link_detail;

inline SurfacePoint insetSeed(SurfacePoint center,SurfacePoint position,double inset) {
    const auto radial=position-center;
    const auto radius=radial.r();
    if(!(radius>0.))throw std::invalid_argument("QTAIM: seed has no radial direction");
    const double guard=8*std::numeric_limits<double>::epsilon()*std::max(1.,center.r());
    return center+radial*(std::max(radius-inset,std::min(radius,.1+guard))/radius);
}

inline LatticeShift latticeRound(SurfacePoint f) {
    LatticeShift result;
    for(size_t k=0;k<3;++k) {
        if(!std::isfinite(f[k])||std::abs(f[k])>INT32_MAX-2.)
            throw std::overflow_error("QTAIM: invalid periodic placement");
        result[k]=static_cast<int32_t>(std::llround(f[k]));
    }
    return result;
}

inline std::pair<SurfacePoint,LatticeShift> wrap(SurfacePoint fraction) {
    const SurfacePoint integral{std::floor(fraction[0]),std::floor(fraction[1]),std::floor(fraction[2])};
    return {fraction-integral,latticeRound(integral)};
}

class CellGeometry {
    const geometry::Cell<double>& cell_;
public:
    std::array<double,3> reciprocal;
    explicit CellGeometry(const geometry::Cell<double>& cell):cell_(cell) {
        const auto inv=cell.cartToFrac();
        for(size_t k=0;k<3;++k)reciprocal[k]=std::hypot(inv.El(k,0),inv.El(k,1),inv.El(k,2));
    }
    LatticeShift nearestShift(SurfacePoint cartesian) const {
        const auto f=cell_.cartToFrac()*cartesian;
        auto initial=latticeRound(f);
        const auto p=cartesian-translation(cell_,initial);
        double best=p.rSq();
        const double radius=std::sqrt(best);
        std::array<int,3> lo{},hi{};
        for(size_t k=0;k<3;++k) {
            lo[k]=int(std::ceil(f[k]-radius*reciprocal[k]-1e-12));
            hi[k]=int(std::floor(f[k]+radius*reciprocal[k]+1e-12));
        }
        for(int x=lo[0];x<=hi[0];++x)for(int y=lo[1];y<=hi[1];++y)for(int z=lo[2];z<=hi[2];++z) {
            const LatticeShift shift{x,y,z};
            const double d=(cartesian-translation(cell_,shift)).rSq();
            if(d<best){best=d;initial=shift;}
        }
        return initial;
    }
};

inline std::vector<SurfacePoint> faceVertices(const voronoi::VoronoiCell& cell,const voronoi::Polygon& face) {
    std::vector<SurfacePoint> result;
    auto edge=face.first_edge_id;
    do {
        const auto& item=cell.topo.edge.get_by_id(edge);
        result.push_back(cell.topo.vert.get_by_id(item.origin_vertex_id).pos);
        edge=item.next_edge_id;
    }while(edge!=face.first_edge_id);
    return result;
}

struct Seeds {
    std::vector<SurfacePoint> fractions;
    std::vector<LatticeShift> wraps;
    std::vector<size_t> owners;
    void append(SurfacePoint f,size_t owner) {
        const auto [point,shift]=wrap(f);
        fractions.push_back(point);wraps.push_back(shift);owners.push_back(owner);
    }
    LatticeShift shift(size_t i,const voronoi::Polygon& face)const {
        const auto s=face.other_shift.get_shift();
        return subtractShift({s[0],s[1],s[2]},subtractShift(wraps[face.other_cell],wraps[i]));
    }
};

inline void reassignIslands(const std::vector<voronoi::VoronoiCell>& cells,Seeds& seeds,size_t nuclei,
                            std::span<const size_t> anchors={}) {
    std::vector<uint8_t> connected(cells.size());
    const auto flood=[&](size_t start,auto& seen){
        std::vector<size_t> component{start};
        seen[start]=1;
        for(size_t next=0;next<component.size();++next) {
            const auto i=component[next];
            for(size_t f=0;f<cells[i].topo.face.size();++f) {
                const auto& face=cells[i].topo.face.data()[f];
                const size_t j=face.other_cell;
                if((face._pad&1)||j>=cells.size()||seen[j]||seeds.owners[i]!=seeds.owners[j]||
                   seeds.shift(i,face)!=LatticeShift{})continue;
                seen[j]=1;component.push_back(j);
            }
        }
        return component;
    };
    if(anchors.empty()) {
        for(size_t i=cells.size()-nuclei;i<cells.size();++i)flood(i,connected);
    } else for(const auto anchor:anchors)flood(anchor,connected);
    auto seen=connected;
    std::vector<std::vector<size_t>> islands;
    for(size_t i=0;i<seen.size();++i)if(!seen[i])islands.push_back(flood(i,seen));
    using Contact=std::pair<size_t,LatticeShift>;
    size_t pending=islands.size();
    while(pending) {
        bool progress=false;
        for(auto& island:islands) {
            if(island.empty())continue;
            std::vector<std::pair<Contact,double>> contacts;
            for(auto i:island)for(size_t f=0;f<cells[i].topo.face.size();++f) {
                const auto& face=cells[i].topo.face.data()[f];
                const size_t j=face.other_cell;
                if((face._pad&1)||j>=cells.size()||!connected[j])continue;
                const auto p=faceVertices(cells[i],face);
                double area=0.;
                for(size_t k=1;k+1<p.size();++k)area+=cross(p[k]-p[0],p[k+1]-p[0]).r()*.5;
                contacts.push_back({{seeds.owners[j],seeds.shift(i,face)},area});
            }
            if(contacts.empty())continue;
            std::stable_sort(contacts.begin(),contacts.end(),[](auto& a,auto& b){return a.first<b.first;});
            Contact best{};
            double largest=-1.;
            for(size_t i=0;i<contacts.size();) {
                const auto group=contacts[i].first;
                double total=0.;
                do{total+=contacts[i++].second;}while(i<contacts.size()&&contacts[i].first==group);
                if(total>largest){largest=total;best=group;}
            }
            for(auto i:island){seeds.owners[i]=best.first;seeds.wraps[i]=subtractShift(seeds.wraps[i],best.second);connected[i]=1;}
            island.clear();--pending;progress=true;
        }
        if(!progress)throw std::runtime_error("QTAIM: disconnected Voronoi cells have no path to a nucleus");
    }
}

struct Polygon {
    InterfaceKey interface;
    std::vector<SurfacePoint> points;
};

struct Tessellation {
    std::vector<Polygon> polygons;
    double cutoff;
    size_t seed_count;
    bool center_fans=false;
};

inline Tessellation partitionPolygons(const std::vector<voronoi::VoronoiCell>& cells,Seeds seeds,
    std::span<const StableAtomId> atoms,const geometry::Cell<double>& cell,double cutoff,
    std::span<const size_t> anchors={}) {
    reassignIslands(cells,seeds,atoms.size(),anchors);
    Tessellation result{{},cutoff,seeds.fractions.size()};
    for(size_t i=0;i<cells.size();++i)for(size_t f=0;f<cells[i].topo.face.size();++f) {
        const auto& face=cells[i].topo.face.data()[f];
        const size_t j=face.other_cell;
        if((face._pad&1)||j>=cells.size()||i>j||
           (i==j&&face.other_shift.get_code()<=geometry::ShiftCode::inverse(face.other_shift.get_code())))continue;
        const auto shift=seeds.shift(i,face);
        const auto a=atoms[seeds.owners[i]],b=atoms[seeds.owners[j]];
        if(a==b&&shift==LatticeShift{})continue;
        const auto face_key=canonicalInterface(a,b,shift);
        auto points=faceVertices(cells[i],face);
        const auto offset=translation(cell,add(seeds.wraps[i],face_key.rebase));
        // Keep the first corner fixed when reversing, for deterministic ear tie-breaking.
        if(face_key.orientation==Orientation::Reverse)std::reverse(points.begin()+1,points.end());
        for(auto& point:points)point+=offset;
        result.polygons.push_back({face_key.key,std::move(points)});
    }
    return result;
}

enum class SeedSampling { Vertices,TriangleCentroids };

inline Tessellation voronoiPolygons(const IndependentBasins& state,const geometry::Cell<double>& cell,
                                    double inset,voronoi::WorkerPool* pool,SeedSampling sampling=SeedSampling::Vertices) {
    Seeds seeds;
    const auto& topology=state.topology();
    const auto append=[&](size_t owner,SurfacePoint p) {
        seeds.append(cell.cartToFrac()*insetSeed(topology.shells[owner].nucleus,p,inset),owner);
    };
    if(sampling==SeedSampling::Vertices) {
        for(size_t i=0;i<state.positions().size();++i)append(topology.owners[i],state.positions()[i]);
    } else {
        for(size_t owner=0;owner<topology.shells.size();++owner) {
            const auto& shell=topology.shells[owner];
            for(size_t i=shell.first_triangle;i<shell.end_triangle;++i) {
                const auto& v=topology.triangles[i].vertices;
                const auto& p=state.positions();
                append(owner,(p[v[0]]+p[v[1]]+p[v[2]])/3.);
            }
        }
    }
    for(size_t i=0;i<topology.shells.size();++i)
        seeds.append(cell.cartToFrac()*topology.shells[i].nucleus,i);
    voronoi::VoronoiPipeline pipeline;
    pipeline.pool=pool;
    double cutoff=0.;
    for(double candidate:{1.5,2.5,3.5,4.5}) {
        pipeline.build(seeds.fractions,cell,candidate,true);
        const auto check=pipeline.validatePartition(false);
        double radius2=0.;
        for(const auto& c:pipeline.context.cells)for(size_t v=0;v<c.topo.vert.size();++v)
            radius2=std::max(radius2,(c.topo.vert.data()[v].pos-c.meta.center).rSq());
        if(!check.seed_faces&&!check.empty_cells&&4.*radius2<candidate*candidate){cutoff=candidate;break;}
    }
    if(!cutoff)throw std::runtime_error("QTAIM: seed Voronoi cannot certify the neighbor range");
    const auto& cells=pipeline.context.cells;
    std::vector<StableAtomId> atoms;
    for(const auto& shell:topology.shells)atoms.push_back(shell.atom);
    return partitionPolygons(cells,std::move(seeds),atoms,cell,cutoff);
}

class UnionFind {
    std::vector<size_t> parent_;
public:
    explicit UnionFind(size_t n):parent_(n){std::iota(parent_.begin(),parent_.end(),size_t{});}
    size_t root(size_t i) {
        while(i!=parent_[i]){parent_[i]=parent_[parent_[i]];i=parent_[i];}
        return i;
    }
    void join(size_t i,size_t j) {
        i=root(i);j=root(j);
        if(i>j)std::swap(i,j);
        parent_[j]=i;
    }
};

inline void triangulate(SharedRepairMesh& mesh,InterfaceKey key,std::vector<PeriodicVertexRef> vertices,
                        bool center_fan=false) {
    vertices.erase(std::unique(vertices.begin(),vertices.end()),vertices.end());
    if(vertices.size()>1&&vertices.front()==vertices.back())vertices.pop_back();
    if(vertices.size()<3)return;
    std::vector<SurfacePoint> p;
    for(auto ref:vertices)p.push_back(position(mesh,ref));
    SurfacePoint normal{};
    for(size_t i=1;i+1<p.size();++i)normal+=cross(p[i]-p[0],p[i+1]-p[0]);
    if(normal.rSq()==0.)return;
    if(center_fan&&p.size()>3) {
        SurfacePoint center{};
        for(const auto& point:p)center+=point;
        const auto [f,shift]=wrap(mesh.cell.cartToFrac()*(center/double(p.size())));
        const PeriodicVertexRef middle{independent_detail::index(mesh.positions.size()),shift};
        mesh.positions.push_back(mesh.cell.fracToCart()*f);
        for(size_t i=0;i<vertices.size();++i)
            mesh.triangles.push_back({key,{vertices[i],vertices[(i+1)%vertices.size()],middle}});
        return;
    }
    std::vector<size_t> remaining(p.size());
    std::iota(remaining.begin(),remaining.end(),size_t{});
    const auto turn=[&](size_t a,size_t b,size_t c){return dot(cross(p[b]-p[a],p[c]-p[a]),normal);};
    const auto emit=[&](size_t a,size_t b,size_t c) {
        mesh.triangles.push_back({key,{vertices[a],vertices[b],vertices[c]}});
    };
    while(remaining.size()>3) {
        const auto n=remaining.size();
        double shortest=INFINITY;
        size_t ear=n;
        std::pair<size_t,size_t> diagonal{};
        for(size_t i=0;i<n;++i) {
            const auto a=remaining[(i+n-1)%n],b=remaining[i],c=remaining[(i+1)%n];
            if(turn(a,b,c)<=0.||(n==4&&turn(a,c,remaining[(i+2)%n])<=0.))continue;
            const auto length=(p[a]-p[c]).rSq();
            const std::pair ids{std::min(a,c),std::max(a,c)};
            if(length<shortest||(length==shortest&&ids<diagonal)){ear=i;shortest=length;diagonal=ids;}
        }
        if(ear==n)throw std::runtime_error("QTAIM: cannot triangulate Voronoi polygon");
        emit(remaining[(ear+n-1)%n],remaining[ear],remaining[(ear+1)%n]);
        remaining.erase(remaining.begin()+ear);
    }
    if(turn(remaining[0],remaining[1],remaining[2])<=0.)throw std::runtime_error("QTAIM: degenerate Voronoi triangle");
    emit(remaining[0],remaining[1],remaining[2]);
}

inline SharedRepairMesh assemble(const Tessellation& raw,const geometry::Cell<double>& cell,double tolerance) {
    struct PointImage {size_t point;SurfacePoint p;double key;};
    std::vector<SurfacePoint> fractional,wrapped;
    std::vector<PointImage> images;
    const CellGeometry geometry(cell);
    for(const auto& polygon:raw.polygons)for(const auto& point:polygon.points) {
        const auto f=cell.cartToFrac()*point;
        const auto base=wrap(f).first;
        const size_t i=fractional.size();
        fractional.push_back(f);
        wrapped.push_back(cell.fracToCart()*base);
        std::array<int,3> lo{},hi{};
        for(size_t k=0;k<3;++k) {
            if(base[k]<=geometry.reciprocal[k]*tolerance)hi[k]=1;
            if(1.-base[k]<=geometry.reciprocal[k]*tolerance)lo[k]=-1;
        }
        for(int x=lo[0];x<=hi[0];++x)for(int y=lo[1];y<=hi[1];++y)for(int z=lo[2];z<=hi[2];++z) {
            const auto p=wrapped.back()+translation(cell,{x,y,z});
            images.push_back({i,p,p[0]+p[1]+p[2]});
        }
    }
    std::sort(images.begin(),images.end(),[](auto& a,auto& b){
        return std::tie(a.key,a.p[0],a.p[1],a.p[2])<std::tie(b.key,b.p[0],b.p[1],b.p[2]);
    });
    UnionFind unions(fractional.size());
    // Exact duplicates are abundant in a Voronoi tessellation. Join them once
    // before comparing neighboring positions in the tolerance window.
    size_t n=0;
    for(const auto& entry:images) {
        if(n&&entry.p[0]==images[n-1].p[0]&&entry.p[1]==images[n-1].p[1]&&entry.p[2]==images[n-1].p[2])
            unions.join(entry.point,images[n-1].point);
        else images[n++]=entry;
    }
    images.resize(n);
    const double interval=std::sqrt(3.)*tolerance;
    for(size_t i=0;i<images.size();++i)
        for(size_t j=i+1;j<images.size()&&images[j].key-images[i].key<=interval;++j)
            if((images[j].p-images[i].p).rSq()<=tolerance*tolerance)unions.join(images[i].point,images[j].point);
    SharedRepairMesh mesh{cell};
    std::vector<SurfaceIndex> ids(fractional.size(),invalid_surface_index);
    std::vector<PeriodicVertexRef> vertices;
    size_t next=0;
    for(const auto& polygon:raw.polygons) {
        vertices.clear();
        for(size_t i=0;i<polygon.points.size();++i,++next) {
            const auto root=unions.root(next);
            if(ids[root]==invalid_surface_index) {
                ids[root]=static_cast<SurfaceIndex>(mesh.positions.size());
                mesh.positions.push_back(wrapped[root]);
            }
            vertices.push_back({ids[root],latticeRound(fractional[next]-cell.cartToFrac()*wrapped[root])});
        }
        triangulate(mesh,polygon.interface,vertices,raw.center_fans);
    }
    return mesh;
}

inline void completeOpenInterfaces(SharedRepairMesh& mesh) {
    const auto audit=auditShortLinkMesh(mesh,false);
    if(audit.edges.empty())return;
    struct Side {StableAtomId atom;PeriodicVertexRef from,to;auto operator<=>(const Side&) const=default;};
    std::vector<Side> sides;
    for(const auto& edge:audit.edges) {
        if(edge.incidence!=1||std::abs(edge.orientation)!=1)
            throw std::runtime_error("QTAIM: unmatched Voronoi interface has invalid edge incidence");
        sides.push_back(edge.orientation>0?Side{edge.basin,edge.a,edge.b}:Side{edge.basin,edge.b,edge.a});
    }
    std::sort(sides.begin(),sides.end());
    for(size_t i=1;i<sides.size();++i)
        if(sides[i].atom==sides[i-1].atom&&sides[i].from==sides[i-1].from)
            throw std::runtime_error("QTAIM: boundary of a missing Voronoi face branches");
    struct Cycle {StableAtomId atom;std::vector<PeriodicVertexRef> vertices;std::vector<SurfaceIndex> signature;};
    std::vector<Cycle> cycles;
    std::vector<uint8_t> visited(sides.size());
    for(size_t i=0;i<sides.size();++i)if(!visited[i]) {
        Cycle c{sides[i].atom};
        size_t next=i;
        do {
            if(visited[next])throw std::runtime_error("QTAIM: non-closed Voronoi boundary chain");
            visited[next]=1;
            const auto v=sides[next];
            c.vertices.push_back(v.from);c.signature.push_back(v.from.vertex);
            auto it=std::lower_bound(sides.begin(),sides.end(),std::pair{v.atom,v.to},
                [](const Side& s,const auto& key){return std::pair{s.atom,s.from}<key;});
            if(it==sides.end()||it->atom!=v.atom||it->from!=v.to)
                throw std::runtime_error("QTAIM: missing Voronoi boundary successor");
            next=it-sides.begin();
        }while(next!=i);
        std::sort(c.signature.begin(),c.signature.end());
        if(c.signature.size()<3||std::adjacent_find(c.signature.begin(),c.signature.end())!=c.signature.end())
            throw std::runtime_error("QTAIM: invalid missing Voronoi face cycle");
        cycles.push_back(std::move(c));
    }
    std::sort(cycles.begin(),cycles.end(),[](auto& a,auto& b){
        return std::tie(a.signature,a.atom,a.vertices)<std::tie(b.signature,b.atom,b.vertices);
    });
    for(size_t i=0;i<cycles.size();) {
        size_t j=i+1;
        while(j<cycles.size()&&cycles[j].signature==cycles[i].signature)++j;
        if(j-i!=2)throw std::runtime_error("QTAIM: Voronoi boundary is missing its opposite cycle");
        const auto& a=cycles[i];const auto& b=cycles[i+1];
        const size_t n=a.vertices.size();
        const auto start=std::find_if(b.vertices.begin(),b.vertices.end(),[&](auto v){return v.vertex==a.vertices[0].vertex;})-b.vertices.begin();
        const auto shift=subtractShift(a.vertices[0].shift,b.vertices[start].shift);
        for(size_t k=0;k<n;++k) {
            const auto other=b.vertices[(start+n-k)%n];
            if(a.vertices[k]!=PeriodicVertexRef{other.vertex,add(other.shift,shift)})
                throw std::runtime_error("QTAIM: unmatched Voronoi cycle placement");
        }
        auto ring=a.vertices;
        std::reverse(ring.begin(),ring.end());
        const auto anchor=position(mesh,ring[0]);
        SurfacePoint normal{};
        for(size_t k=1;k+1<n;++k)
            normal+=cross(position(mesh,ring[k])-anchor,position(mesh,ring[k+1])-anchor);
        if(normal.rSq()==0.||std::any_of(ring.begin(),ring.end(),[&](auto v){
           return std::abs(dot(normal,position(mesh,v)-anchor))>1.e-6*normal.r();}))
            throw std::runtime_error("QTAIM: nonplanar missing Voronoi face");
        const auto key=canonicalInterface(a.atom,b.atom,shift);
        if(key.orientation==Orientation::Reverse)std::reverse(ring.begin(),ring.end());
        for(auto& v:ring)v.shift=add(v.shift,key.rebase);
        triangulate(mesh,key.key,std::move(ring));
        i=j;
    }
    if(!auditShortLinkMesh(mesh,false).edges.empty())
        throw std::runtime_error("QTAIM: repaired Voronoi boundaries are open");
}

inline size_t independentVertexCount(const SharedRepairMesh& mesh) {
    std::vector<std::pair<StableAtomId,PeriodicVertexRef>> refs;
    refs.reserve(mesh.triangles.size()*6);
    for(const auto& triangle:mesh.triangles)for(auto r:triangle.vertices) {
        refs.push_back({triangle.interface.a,r});
        r.shift=subtractShift(r.shift,triangle.interface.shift);
        refs.push_back({triangle.interface.b,r});
    }
    sortUnique(refs);
    return refs.size();
}

inline void validateBasins(const SharedRepairMesh& mesh,std::span<const BasinCenter> centers,double spacing) {
    const auto surfaces=makeSharedSurface(mesh,centers,spacing);
    const auto basins=makeIndependentBasins(surfaces,centers);
    for(const auto& basin:basins.topology().shells) {
        const auto boundary=makeBasinBoundary(basins,basin.atom);
        if(!(boundary.signedMeshVolume()>0.)||boundary.locateFromExterior(basin.nucleus)!=BasinPointLocation::Inside)
            throw std::invalid_argument(independent_detail::basinFailure(basin.atom,"nucleus outside rebuilt shell"));
    }
}

inline std::pair<SharedRepairMesh,double> assembleValidated(const Tessellation& raw,const geometry::Cell<double>& cell,
                                                           std::span<const BasinCenter> centers,double spacing) {
    std::string last;
    for(double tolerance:{1e-7,3e-7,1e-6,1.3e-4}) {
        try {
            auto mesh=assemble(raw,cell,tolerance);
            completeOpenInterfaces(mesh);
            junction_qem_detail::compactMesh(mesh,nullptr);
            validateBasins(mesh,centers,spacing);
            return {std::move(mesh),tolerance};
        }catch(const std::invalid_argument& e){last=e.what();}
         catch(const std::runtime_error& e){last=e.what();}
    }
    throw std::runtime_error("QTAIM: unable to assemble Voronoi shells: "+last);
}

inline SharedRepairMesh simplifyFaces(const SharedRepairMesh& mesh,double tolerance,double h,
                              voronoi::WorkerPool* pool,bool short_pass=false) {
    namespace fq=face_qem_detail;
    if (mesh.triangles.empty()) return mesh;
    std::vector<InterfaceKey> groups;
    std::vector<PeriodicVertexRef> placements;
    for (const auto& t : mesh.triangles) {
        groups.push_back(t.interface);
        placements.insert(placements.end(), t.vertices.begin(), t.vertices.end());
    }
    sortUnique(groups);
    sortUnique(placements);
    if (placements.size() >= invalid_surface_index)
        throw std::length_error("QTAIM: too many placed vertices for face QEM");

    // Copies of the same periodic vertex must keep their relative positions,
    // including across patches that use different placements of the seam.
    std::vector<uint8_t> fixed_vertex(mesh.positions.size());
    for (size_t i = 1; i < placements.size(); ++i)
        if (placements[i - 1].vertex == placements[i].vertex)
            fixed_vertex[placements[i].vertex] = 1;
    for (const auto& edge : mesh.contacts)
        fixed_vertex[edge.a] = fixed_vertex[edge.b] = 1;
    std::vector<uint8_t> fixed;
    fixed.reserve(placements.size());
    fq::Mesh input{};
    input.placed = true;
    input.points.reserve(placements.size());
    for (const auto ref : placements) {
        const auto p = position(mesh, ref);
        input.points.push_back({p[0], p[1], p[2]});
        fixed.push_back(fixed_vertex[ref.vertex]);
    }
    for (const auto& t : mesh.triangles) {
        fq::Face face;
        face.group = static_cast<fq::Index>(std::lower_bound(groups.begin(),groups.end(),t.interface)-groups.begin());
        for (size_t k = 0; k < 3; ++k)
            face.v[k] = static_cast<fq::Index>(
                std::lower_bound(placements.begin(), placements.end(), t.vertices[k]) - placements.begin());
        input.faces.push_back(face);
    }
    auto partition=fq::split(input,std::move(fixed));
    const auto workers=pool?std::min(pool->size(),partition.order.size()):size_t{1};
    relaxation_detail::parallel(pool,workers,[&](size_t worker,auto&) {
        for(size_t i=0;i<partition.order.size();++i) {
            const auto column=i%workers;
            const auto slot=(i/workers)%2==0?column:workers-1-column;
            if(worker!=slot)continue;
            auto& patch=partition.patches[partition.order[i]];
            patch.worker=std::make_unique<fq::Simplifier>(patch.mesh,patch.fixed,true,h,short_pass);
            patch.worker->prepare(nullptr,std::move(patch.incidence));
            patch.worker->run(0,tolerance*tolerance);
        }
    },"qtaim.repartition.face-qem");
    std::vector<fq::Index> origins;
    const auto result=fq::combine(input,partition,origins);
    SharedRepairMesh reduced{mesh.cell};
    std::vector<SurfaceIndex> old_to_new(mesh.positions.size(), invalid_surface_index);
    const auto retain = [&](SurfaceIndex original) {
        auto& next = old_to_new[original];
        if (next != invalid_surface_index) return next;
        next = independent_detail::index(reduced.positions.size());
        reduced.positions.push_back(mesh.positions[original]);
        if (original < mesh.memberships.size())
            reduced.memberships.push_back(mesh.memberships[original]);
        else
            reduced.memberships.emplace_back();
        return next;
    };
    std::vector<PeriodicVertexRef> output_refs;
    output_refs.reserve(result.points.size());
    for (size_t i = 0; i < result.points.size(); ++i) {
        const auto original = placements[origins[i]];
        if (partition.fixed[origins[i]]) {
            output_refs.push_back({retain(original.vertex), original.shift});
        } else {
            const auto p = result.points[i];
            const auto [wrapped, shift] = wrap(mesh.cell.cartToFrac() * SurfacePoint{p.x, p.y, p.z});
            output_refs.push_back({independent_detail::index(reduced.positions.size()), shift});
            reduced.positions.push_back(mesh.cell.fracToCart() * wrapped);
            reduced.memberships.emplace_back();
        }
    }
    for(const auto& face:result.faces) {
        reduced.triangles.push_back({groups[face.group],
            {output_refs[face.v[0]],output_refs[face.v[1]],output_refs[face.v[2]]}});
    }
    for (auto edge : mesh.contacts) {
        edge.a = retain(edge.a);
        edge.b = retain(edge.b);
        if (edge.b < edge.a) {
            std::swap(edge.a, edge.b);
            edge.shift = subtractShift({}, edge.shift);
        }
        reduced.contacts.push_back(edge);
    }
    junction_qem_detail::compactMesh(reduced,nullptr);
    return reduced;
}
} // namespace repartition_detail

struct RepartitionReport {
    double cutoff=0.,weld_tolerance=0.,face_tolerance=0.;
    size_t input_vertices=0,raw_vertices=0,face_vertices=0;
    double voronoi_seconds=0.,assembly_seconds=0.,face_seconds=0.,junction_seconds=0.;
    JunctionQemReport junctions;
    double accepted_inset=0.;
    size_t assembly_attempts=0;
    std::string symmetry_rejection;
};

struct RepartitionResult {
    SharedRepairMesh mesh;
    RepartitionReport report;
};
using RepartitionObserver=std::function<void(std::string_view,double)>;

namespace repartition_detail {

struct CoincidentSeedImages : std::runtime_error {
    CoincidentSeedImages() : std::runtime_error("QTAIM: coincident periodic seed images") {}
};

template<class Cut>
inline SharedRepairMesh buildValidatedPartition(const IndependentBasins& state,const geometry::Cell<double>& cell,
    std::span<const BasinCenter> centers,double initial_inset,double spacing,voronoi::WorkerPool* pool,
    const RepartitionObserver& observe,RepartitionReport& report,const Cut& cut) {
    constexpr size_t max_retries=3;
    constexpr double inset_increment=.05;
    report.input_vertices=state.positions().size();
    for(size_t retry=0;;++retry) {
        const auto inset=initial_inset+double(retry)*inset_increment;
        auto start=Clock::now();
        std::optional<Tessellation> raw;
        try {
            raw.emplace(cut(inset));
        } catch (const CoincidentSeedImages&) {
            const auto cut_seconds=seconds(start);
            report.voronoi_seconds+=cut_seconds;
            if(observe)observe("seed_voronoi_rejected",cut_seconds);
            if(retry==max_retries)throw;
            continue;
        }
        const auto cut_seconds=seconds(start);
        report.voronoi_seconds+=cut_seconds;
        if(observe)observe("seed_voronoi",cut_seconds);
        start=Clock::now();
        ++report.assembly_attempts;
        std::optional<std::pair<SharedRepairMesh,double>> assembled;
        try {
            assembled=assembleValidated(*raw,cell,centers,spacing);
        } catch(const std::runtime_error& error) {
            if(retry==max_retries)
                throw std::runtime_error(std::string(error.what())+" after "+std::to_string(report.assembly_attempts)+
                    " attempts, last inset "+std::to_string(inset)+" A");
        }
        const auto assembly_seconds=seconds(start);
        report.assembly_seconds+=assembly_seconds;
        if(observe)observe(assembled?"assembly":"assembly_rejected",assembly_seconds);
        if(!assembled)continue;
        auto [mesh,weld]=std::move(*assembled);
        report.cutoff=raw->cutoff;
        report.accepted_inset=inset;
        report.weld_tolerance=weld;
        report.raw_vertices=independentVertexCount(mesh);
        return mesh;
    }
}

} // namespace repartition_detail

inline RepartitionResult repartitionSharedBasins(const IndependentBasins& state,const geometry::Cell<double>& cell,
                                           std::span<const BasinCenter> centers,double inset,double hm,double he,
                                           voronoi::WorkerPool* pool=nullptr,
                                           const RepartitionObserver& observe={}) {
    using namespace repartition_detail;
    if(!std::isfinite(inset)||inset<0.||!(hm>0.)||!std::isfinite(hm)||!(he>0.)||!std::isfinite(he)||
       centers.size()!=state.topology().shells.size())
        throw std::invalid_argument("QTAIM: invalid shared repartition options");
    RepartitionReport report;
        const auto mesh=buildValidatedPartition(state,cell,centers,inset,hm,pool,observe,report,
        [&](double attempt){return voronoiPolygons(state,cell,attempt,pool);});
    auto begin=Clock::now();
    const double face_tolerance=hm/2.;
    auto reduced=simplifyFaces(mesh,face_tolerance,hm,pool);
    validateBasins(reduced,centers,hm);
    report.face_tolerance=face_tolerance;
    report.face_vertices=independentVertexCount(reduced);
    report.face_seconds=seconds(begin);
    if(observe)observe("face_qem",report.face_seconds);
    begin=Clock::now();
    report.junctions=simplifySharedJunctions(reduced,{he},pool);
    validateBasins(reduced,centers,hm);
    report.junction_seconds=seconds(begin);
    if(observe)observe("junction_qem",report.junction_seconds);
    return {std::move(reduced),report};
}
} // namespace cpplib::qtaim
