// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <memory>
#include <numeric>
#include <iomanip>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <span>
#include <vector>
#include <unordered_set>
namespace cpplib::qtaim::face_qem_detail {

using Index = uint32_t;
using Clock = std::chrono::steady_clock;
struct Vec {
    double x{}, y{}, z{};
    Vec operator+(Vec v) const { return {x+v.x,y+v.y,z+v.z}; }
    Vec operator-(Vec v) const { return {x-v.x,y-v.y,z-v.z}; }
    Vec operator*(double f) const { return {x*f,y*f,z*f}; }
};
inline double dot(Vec a,Vec b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
inline Vec cross(Vec a,Vec b) { return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
struct Quadric {
    // d^T A d + 2 b^T d + c in a frame with origin at the vertex.
    std::array<double,6> a{};
    Vec b{};
    double c{};
    double weight{};
    Vec matrix(Vec d) const {
        return {a[0]*d.x+a[1]*d.y+a[2]*d.z,a[1]*d.x+a[3]*d.y+a[4]*d.z,
                a[2]*d.x+a[4]*d.y+a[5]*d.z};
    }
    double eval(Vec d) const { return dot(d,matrix(d))+2*dot(b,d)+c; }
    void addPlane(Vec n,double w) {
        weight+=w;
        const std::array<double,6> m{n.x*n.x,n.x*n.y,n.x*n.z,n.y*n.y,n.y*n.z,n.z*n.z};
        for (size_t i=0;i<a.size();++i) a[i]+=m[i]*w;
    }
    void addInFrame(const Quadric& q,Vec oldToNew) {
        c+=q.eval(oldToNew);
        weight+=q.weight;
        b=b+q.b+q.matrix(oldToNew);
        for(size_t i=0;i<a.size();++i) a[i]+=q.a[i];
    }
};
struct Face {
    std::array<Index,3> v{};
    Index group{};
};
struct Mesh {
    Vec box;
    std::vector<Vec> points;
    std::vector<Face> faces;
    std::array<Vec,3> basis{};
    bool placed = false;
};
struct Vertex {
    Vec p;
    Quadric q;
    std::vector<Index> faces;
    Index revision{};
    bool active=true;
    bool pinned=false;
};
struct Candidate {
    double cost{};
    Vec p;
    Index keep{},drop{},keepRevision{},dropRevision{};
    bool shortEdge=false;
    bool operator<(const Candidate& e) const {
        if (cost!=e.cost) return cost>e.cost;
        if (keep!=e.keep) return keep>e.keep;
        return drop>e.drop;
    }
};
struct ShortEdgePassTiming {
    double adjacencySeconds=0,scanSeconds=0,collapseSeconds=0;
};

class Simplifier {
    const Vec box;
    const std::array<Vec,3> basis;
    const bool placed;
    std::array<Vec,3> inverse{};
    std::vector<Vertex> vertices;
    std::vector<Face> faces;
    std::vector<uint8_t> alive;
    std::vector<Index> touchedAt;
    std::vector<Index> touched;
    std::vector<Index> keepNeighbors;
    std::vector<Index> dropNeighbors;
    std::vector<Index> opposite;
    std::vector<Index> neighbors;
    std::vector<Index> mergedFaces;
    std::priority_queue<Candidate> queue;
    Index generation{};
    Index remaining{};
    bool preservePinnedEdges=false;
    bool useRmsError=false;
    double maxCollapseLengthSquared=INFINITY;
    double shortEdgeLimitSquared=0.;
    bool collapsingShortEdges=false;
    size_t shortEdgeCollapses=0;
    double longestCollapseSquared=0.;
    Index pinnedCount{};
    size_t rejected{};

    Vec cartesian(Vec f) const {
        return basis[0]*f.x+basis[1]*f.y+basis[2]*f.z;
    }
    Vec fractional(Vec p) const {
        return {dot(p,inverse[0]),dot(p,inverse[1]),dot(p,inverse[2])};
    }
    Vec periodic(Vec d) const {
        if (placed) return d;
        if(box.x==0) {
            const auto frac=fractional(d);
            const Vec f{frac.x-std::nearbyint(frac.x),frac.y-std::nearbyint(frac.y),frac.z-std::nearbyint(frac.z)};
            auto best=cartesian(f);
            auto distance=dot(best,best);
            const auto radius=std::sqrt(distance);
            const double values[]{f.x,f.y,f.z};
            int lo[3],hi[3];
            for(size_t k=0;k<3;++k) {
                const double bound=radius*std::sqrt(dot(inverse[k],inverse[k]))+1e-12;
                lo[k]=int(std::ceil(values[k]-bound));
                hi[k]=int(std::floor(values[k]+bound));
            }
            for(int x=lo[0];x<=hi[0];++x)for(int y=lo[1];y<=hi[1];++y)for(int z=lo[2];z<=hi[2];++z) {
                const auto p=cartesian({f.x-x,f.y-y,f.z-z});
                const auto squared=dot(p,p);
                if(squared<distance) {distance=squared;best=p;}
            }
            return best;
        }
        return {d.x-box.x*std::nearbyint(d.x/box.x),d.y-box.y*std::nearbyint(d.y/box.y),
                d.z-box.z*std::nearbyint(d.z/box.z)};
    }
    Vec wrap(Vec d) const {
        if (placed) return d;
        if(box.x==0) {
            const auto f=fractional(d);
            return cartesian({f.x-std::floor(f.x),f.y-std::floor(f.y),f.z-std::floor(f.z)});
        }
        return {d.x-box.x*std::floor(d.x/box.x),d.y-box.y*std::floor(d.y/box.y),
                d.z-box.z*std::floor(d.z/box.z)};
    }
    static bool contains(const Face& f,Index i) {
        return f.v[0]==i||f.v[1]==i||f.v[2]==i;
    }
    static void sortUnique(std::vector<Index>& items) {
        std::sort(items.begin(),items.end());
        items.erase(std::unique(items.begin(),items.end()),items.end());
    }
    Vec normal(Vec a,Vec b,Vec c) const { return cross(periodic(b-a),periodic(c-a)); }
    void gather(Index i,std::vector<Index>& out) const {
        out.clear();
        for(Index fi:vertices[i].faces) if(alive[fi]) {
            for(Index j:faces[fi].v) if(j!=i) out.push_back(j);
        }
        sortUnique(out);
    }
    void push(Index a,Index b) {
        if(vertices[a].pinned&&vertices[b].pinned) return;
        if(vertices[b].pinned) std::swap(a,b);
        Vertex& u=vertices[a];
        Vertex& v=vertices[b];
        const Vec d=periodic(v.p-u.p);
        const double squaredLength=dot(d,d);
        if(squaredLength<shortEdgeLimitSquared) {
            queue.push({squaredLength-shortEdgeLimitSquared,u.p,a,b,u.revision,v.revision,true});
            return;
        }
        if(collapsingShortEdges)return;
        if(squaredLength>maxCollapseLengthSquared) return;
        double t=0;
        if(!u.pinned) {
            const double h=dot(d,u.q.matrix(d)+v.q.matrix(d));
            const double g=dot(d,u.q.b+v.q.b-v.q.matrix(d));
            if(h>1e-26) t=std::clamp(-g/h,0.,1.);
            else if(g<0) t=1.;
            else if(g==0) t=.5;
        }
        const double error=u.q.eval(d*t)+v.q.eval(d*(t-1));
        const double cost=useRmsError ? error/(u.q.weight+v.q.weight) : error;
        queue.push({std::max(0.,cost),wrap(u.p+d*t),a,b,u.revision,v.revision});
    }
    bool geometry(const Face& f,const Candidate& e) const {
        std::array<Vec,3> before{},after{};
        for(size_t i=0;i<3;++i) {
            before[i]=vertices[f.v[i]].p;
            after[i]=(f.v[i]==e.keep||f.v[i]==e.drop)?e.p:before[i];
        }
        const Vec n0=normal(before[0],before[1],before[2]);
        const Vec n1=normal(after[0],after[1],after[2]);
        const double old2=dot(n0,n0), new2=dot(n1,n1);
        // A pre-existing degenerate face cannot supply a reliable reference normal.
        if(e.shortEdge&&old2<=1e-26)return true;
        return new2>1e-26 && new2>old2*1e-6 && dot(n0,n1)>.5*std::sqrt(old2*new2);
    }
    bool valid(const Candidate& e) {
        opposite.clear();
        for(Index fi:vertices[e.drop].faces) if(alive[fi] && contains(faces[fi],e.keep)) {
            for(Index v:faces[fi].v) if(v!=e.keep&&v!=e.drop) opposite.push_back(v);
        }
        if(opposite.size()!=2||opposite[0]==opposite[1]) return false;
        gather(e.keep,keepNeighbors);
        gather(e.drop,dropNeighbors);
        size_t common=0;
        for(Index v:dropNeighbors) if(std::binary_search(keepNeighbors.begin(),keepNeighbors.end(),v)) {
            if(v!=opposite[0]&&v!=opposite[1]) return false;
            ++common;
        }
        if(common!=2) return false;
        if(preservePinnedEdges&&vertices[e.keep].pinned) {
            for(Index v:dropNeighbors) if(v!=e.keep&&vertices[v].pinned&&
                    !std::binary_search(keepNeighbors.begin(),keepNeighbors.end(),v)) return false;
        }
        // A common edge in the two links would create a duplicate triangle after collapse.
        bool dropPair=false,keepPair=false;
        for(Index fi:vertices[e.drop].faces) if(alive[fi]) {
            const Face& f=faces[fi];
            if(contains(f,e.keep)) continue;
            dropPair|=contains(f,opposite[0])&&contains(f,opposite[1]);
            if(!geometry(f,e)) return false;
        }
        for(Index fi:vertices[e.keep].faces) if(alive[fi]) {
            const Face& f=faces[fi];
            if(contains(f,e.drop)) continue;
            keepPair|=contains(f,opposite[0])&&contains(f,opposite[1]);
            if(!vertices[e.keep].pinned && !geometry(f,e)) return false;
        }
        return !(dropPair&&keepPair);
    }
    template<bool UpdateQem=true>
    void collapse(const Candidate& e) {
        Vertex& u=vertices[e.keep];
        Vertex& v=vertices[e.drop];
        const auto displacement=periodic(v.p-u.p);
        longestCollapseSquared=std::max(longestCollapseSquared,dot(displacement,displacement));
        if constexpr(UpdateQem) {
            if(!collapsingShortEdges) {
                Quadric q;
                q.addInFrame(u.q,periodic(e.p-u.p));
                q.addInFrame(v.q,periodic(e.p-v.p));
                u.q=q;
            }
        }
        u.p=e.p;
        v.active=false;
        --remaining;
        shortEdgeCollapses+=e.shortEdge;
        for(Index fi:v.faces) if(alive[fi]) {
            Face& f=faces[fi];
            if(contains(f,e.keep)) alive[fi]=0;
            else {
                for(Index& i:f.v) if(i==e.drop) i=e.keep;
            }
        }
        mergedFaces.clear();
        std::set_union(u.faces.begin(),u.faces.end(),v.faces.begin(),v.faces.end(),std::back_inserter(mergedFaces));
        mergedFaces.erase(std::remove_if(mergedFaces.begin(),mergedFaces.end(),
                                         [&](Index i){return !alive[i];}),mergedFaces.end());
        u.faces.swap(mergedFaces);
        v.faces.clear();
        if constexpr (UpdateQem) {
            touched.clear();
            ++generation;
            auto mark=[&](Index i) {
                if(touchedAt[i]!=generation&&vertices[i].active) {
                    touchedAt[i]=generation;
                    touched.push_back(i);
                    ++vertices[i].revision;
                }
            };
            mark(e.keep);
            for(Index i:keepNeighbors) mark(i);
            for(Index i:dropNeighbors) mark(i);
            for(Index a:touched) {
                gather(a,neighbors);
                for(Index b:neighbors) if(a<b||touchedAt[b]!=generation) {
                    push(std::min(a,b),std::max(a,b));
                }
            }
        }
    }
public:
    explicit Simplifier(const Mesh& mesh,std::span<const uint8_t> fixed={},bool useRms=false,double maxCollapseLength=INFINITY,
                        bool short_pass=false)
        :box(mesh.box),basis(mesh.basis),placed(mesh.placed),vertices(mesh.points.size()),faces(mesh.faces),alive(faces.size(),1),
         touchedAt(vertices.size()),remaining(static_cast<Index>(vertices.size())),
         preservePinnedEdges(!fixed.empty()),useRmsError(useRms),maxCollapseLengthSquared(maxCollapseLength*maxCollapseLength) {
        if(short_pass&&std::isfinite(maxCollapseLength))
            shortEdgeLimitSquared=.0001*maxCollapseLengthSquared;
        if(!placed && box.x==0) {
            const auto determinant=dot(basis[0],cross(basis[1],basis[2]));
            if(!std::isfinite(determinant)||std::abs(determinant)<1e-12)throw std::runtime_error("Invalid cell basis");
            for(size_t i=0;i<3;++i)inverse[i]=cross(basis[(i+1)%3],basis[(i+2)%3])*(1/determinant);
        }
        for(Index i=0;i<vertices.size();++i) {
            vertices[i].p=mesh.points[i];
            vertices[i].pinned=!fixed.empty()&&fixed[i];
        }
    }
    Mesh extract(std::vector<Index>& origin) const {
        Mesh result{box};
        result.basis=basis;
        result.placed=placed;
        std::vector<Index> remap(vertices.size());
        origin.clear();
        for(Index i=0;i<vertices.size();++i) if(vertices[i].active) {
            remap[i]=static_cast<Index>(result.points.size());
            origin.push_back(i);
            result.points.push_back(vertices[i].p);
        }
        for(Index i=0;i<faces.size();++i) if(alive[i]) {
            Face f=faces[i];
            for(Index& j:f.v) j=remap[j];
            result.faces.push_back(f);
        }
        return result;
    }
    // Supplied incidence lists contain sorted, unique local triangle indices.
    void cleanShortEdges(ShortEdgePassTiming* timing=nullptr,std::vector<std::vector<Index>> incidence={}) {
        const auto timestamp=[&](){return timing?Clock::now():Clock::time_point{};};
        const auto elapsed=[](Clock::time_point start){return std::chrono::duration<double>(Clock::now()-start).count();};
        const auto adjacencyBegin=timestamp();
        if(incidence.empty()) {
            for(Index i=0;i<faces.size();++i)for(Index j:faces[i].v)vertices[j].faces.push_back(i);
        } else {
            if(incidence.size()!=vertices.size())throw std::invalid_argument("Invalid QEM vertex incidence");
            for(size_t i=0;i<vertices.size();++i)vertices[i].faces=std::move(incidence[i]);
        }
        for(auto& vertex:vertices) {
            if(vertex.pinned||vertex.faces.empty())continue;
            const auto group=faces[vertex.faces.front()].group;
            for(Index i:vertex.faces)if(faces[i].group!=group) {
                vertex.pinned=true;
                break;
            }
        }
        if(timing)timing->adjacencySeconds=elapsed(adjacencyBegin);
        if(shortEdgeLimitSquared>0) {
            collapsingShortEdges=true;
            const auto scanBegin=timestamp();
            for(Index i=0;i<vertices.size();++i) {
                gather(i,neighbors);
                for(Index j:neighbors) if(i<j) push(i,j);
            }
            if(timing)timing->scanSeconds=elapsed(scanBegin);
            const auto collapseBegin=timestamp();
            run(0);
            if(timing)timing->collapseSeconds=elapsed(collapseBegin);
            collapsingShortEdges=false;
        }
    }
    void prepare(ShortEdgePassTiming* timing=nullptr,std::vector<std::vector<Index>> incidence={}) {
        cleanShortEdges(timing,std::move(incidence));
        for(Index i=0;i<faces.size();++i) if(alive[i]) {
            const auto& f=faces[i];
            const Vec n=normal(vertices[f.v[0]].p,vertices[f.v[1]].p,vertices[f.v[2]].p);
            const double r=std::sqrt(dot(n,n));
            if(!(r>0)) throw std::runtime_error("Degenerate input triangle");
            for(Index j:f.v)vertices[j].q.addPlane(n*(1/r),r*.5);
        }
        for(Index i=0;i<vertices.size();++i) {
            if(!vertices[i].active)continue;
            pinnedCount+=vertices[i].pinned;
            gather(i,neighbors);
            for(Index j:neighbors) if(i<j) push(i,j);
        }
    }
    void run(Index target,double maxCost=INFINITY) {
        while(!queue.empty()&&(remaining>target||queue.top().shortEdge)) {
            if(queue.top().cost>maxCost) break;
            const Candidate e=queue.top();
            queue.pop();
            Vertex& u=vertices[e.keep];
            Vertex& v=vertices[e.drop];
            if(!u.active||!v.active||u.revision!=e.keepRevision||v.revision!=e.dropRevision) continue;
            const auto displacement=periodic(v.p-u.p);
            const double squaredLength=dot(displacement,displacement);
            if(e.shortEdge ? squaredLength>=shortEdgeLimitSquared : squaredLength>maxCollapseLengthSquared) continue;
            if(!valid(e)) { ++rejected; continue; }
            collapse(e);
        }
    }
    struct ThresholdReport {
        size_t passes=0, candidates=0, collapses=0;
        bool passLimitReached=false;
    };

    // An edge keeps its vertex IDs until either endpoint is removed. New edges
    // created at the survivor are appended for the next sweep.
    ThresholdReport runThreshold(Index target=0,size_t max_passes=100,
                                 std::span<const std::vector<Index>> symmetry={}) {
        cleanShortEdges();
        struct Edge {Index a,b;};
        const auto key=[](Edge edge) {
            return (uint64_t{edge.a} << 32) | edge.b;
        };
        std::vector<Edge> edges;
        edges.reserve(faces.size()*3/2);
        std::unordered_set<uint64_t> listed;
        listed.reserve(edges.capacity());
        const auto attach=[&](Index a,Index b) {
            const Edge edge{std::min(a,b),std::max(a,b)};
            if(listed.insert(key(edge)).second) edges.push_back(edge);
        };
        for(const auto& face:faces)
            for(size_t j=0;j<3;++j) attach(face.v[j],face.v[(j+1)%3]);

        const auto present=[&](Edge edge) {
            return vertices[edge.a].active && vertices[edge.b].active &&
                std::any_of(vertices[edge.a].faces.begin(),vertices[edge.a].faces.end(),
                    [&](Index face) {return alive[face] && contains(faces[face],edge.b);});
        };
        // A self-symmetry of this face must be applied to all its copies
        // before any edge in the group changes the local mesh.
        std::vector<Candidate> group;
        group.reserve(1+symmetry.size());
        std::vector<size_t> touched_by(symmetry.empty()?0:vertices.size());
        size_t attempt=0;
        const auto append=[&](Index keep,Index drop) {
            for(const auto& item:group) {
                if(item.keep==keep&&item.drop==drop) return true;
                if(item.keep==drop&&item.drop==keep) return false;
            }
            const auto& u=vertices[keep];
            const auto& v=vertices[drop];
            if(!u.active||!v.active||v.pinned) return false;
            const auto displacement=periodic(v.p-u.p);
            if(dot(displacement,displacement)>maxCollapseLengthSquared) return false;
            const auto point=u.pinned ? u.p : wrap(u.p+displacement*.5);
            const Candidate proposal{0.,point,keep,drop,0,0,false};
            if(!valid(proposal)) return false;
            if(!symmetry.empty()) {
                const auto occupied=[&](Index vertex) {return touched_by[vertex]==attempt;};
                if(occupied(keep)||occupied(drop)||
                    std::any_of(keepNeighbors.begin(),keepNeighbors.end(),occupied)||
                    std::any_of(dropNeighbors.begin(),dropNeighbors.end(),occupied))return false;
                touched_by[keep]=touched_by[drop]=attempt;
                for(auto vertex:keepNeighbors)touched_by[vertex]=attempt;
                for(auto vertex:dropNeighbors)touched_by[vertex]=attempt;
            }
            group.push_back(proposal);
            return true;
        };
        ThresholdReport report;
        for(size_t pass=0;pass<max_passes && remaining>target;++pass) {
            const auto before=report.collapses;
            const size_t count=edges.size();
            for(size_t i=0;i<count && remaining>target;++i) {
                const auto edge=edges[i];
                if(!vertices[edge.a].active || !vertices[edge.b].active) continue;
                Index keep=edge.a,drop=edge.b;
                if(vertices[drop].pinned) std::swap(keep,drop);
                if(vertices[drop].pinned) continue;
                const auto& u=vertices[keep];
                const auto displacement=periodic(vertices[drop].p-u.p);
                if(dot(displacement,displacement)>maxCollapseLengthSquared || !present(edge)) continue;

                ++report.candidates;
                ++attempt;
                group.clear();
                if(!append(keep,drop)) continue;
                if(!std::all_of(symmetry.begin(),symmetry.end(),[&](const auto& map) {
                    return append(map[keep],map[drop]);
                })) continue;
                for(const auto& proposal:group) collapse<false>(proposal);
                report.collapses+=group.size();
                for(const auto& proposal:group) {
                    gather(proposal.keep,neighbors);
                    for(Index neighbor:neighbors) attach(proposal.keep,neighbor);
                }
            }
            if(report.collapses==before) break;
            ++report.passes;
            report.passLimitReached=pass+1==max_passes && remaining>target;
            std::erase_if(edges,[&](Edge edge) {
                if(present(edge)) return false;
                listed.erase(key(edge));
                return true;
            });
        }
        return report;
    }

    double longestCollapse() const { return std::sqrt(longestCollapseSquared); }
    size_t shortEdgeCollapseCount() const { return shortEdgeCollapses; }
    void print() const {
        std::cout<<" remaining="<<remaining<<" pinned="<<pinnedCount<<" rejected="<<rejected
                 <<" faces="<<std::count(alive.begin(),alive.end(),uint8_t{1})<<'\n';
    }

};
struct Patch {
    Mesh mesh;
    std::vector<Index> original;
    std::vector<uint8_t> fixed;
    std::vector<std::vector<Index>> incidence;
    std::unique_ptr<Simplifier> worker;
};
struct Partition {
    std::vector<Patch> patches;
    std::vector<uint8_t> fixed;
    std::vector<size_t> order;
    size_t fixedCount{};
};

inline Partition split(const Mesh& input, std::vector<uint8_t> fixed = {}) {
    Partition result;
    result.fixed = std::move(fixed);
    result.fixed.resize(input.points.size());
    constexpr Index unset=~Index{0};
    std::vector<Index> group(input.points.size(),unset);
    size_t patchCount=0;
    for(const auto& f:input.faces) {
        patchCount=std::max(patchCount,size_t(f.group)+1);
        for(Index v:f.v) {
            if(group[v]!=unset&&group[v]!=f.group) result.fixed[v]=1;
            group[v]=f.group;
        }
    }
    result.fixedCount=std::count(result.fixed.begin(),result.fixed.end(),uint8_t{1});
    result.patches.resize(patchCount);
    for(Patch& p:result.patches){p.mesh.box=input.box;p.mesh.basis=input.basis;p.mesh.placed=input.placed;}
    for(const auto& f:input.faces) result.patches[f.group].mesh.faces.push_back(f);
    std::vector<Index> localId(input.points.size(),unset);
    for(Patch& patch:result.patches) {
        for(Index face=0;face<patch.mesh.faces.size();++face)for(Index& v:patch.mesh.faces[face].v) {
            if(localId[v]==unset) {
                localId[v]=static_cast<Index>(patch.original.size());
                patch.original.push_back(v);
                patch.mesh.points.push_back(input.points[v]);
                patch.fixed.push_back(result.fixed[v]);
                patch.incidence.emplace_back();
            }
            v=localId[v];
            patch.incidence[v].push_back(face);
        }
        for(Index v:patch.original) localId[v]=unset;
    }
    result.order.resize(patchCount);
    std::iota(result.order.begin(),result.order.end(),size_t{});
    std::stable_sort(result.order.begin(),result.order.end(),[&](size_t a,size_t b) {
        return result.patches[a].mesh.faces.size()>result.patches[b].mesh.faces.size();
    });
    return result;
}

inline Mesh combine(const Mesh& input,const Partition& partition,std::vector<Index>& origins) {
    Mesh output{input.box};
    output.basis=input.basis;
    output.placed=input.placed;
    origins.clear();
    std::vector<Index> shared(input.points.size());
    for(Index i=0;i<input.points.size();++i) if(partition.fixed[i]) {
        shared[i]=static_cast<Index>(output.points.size());
        output.points.push_back(input.points[i]);
        origins.push_back(i);
    }
    std::vector<Index> origin,mapping;
    for(const Patch& patch:partition.patches) {
        Mesh local=patch.worker->extract(origin);
        mapping.resize(origin.size());
        for(size_t i=0;i<origin.size();++i) {
            const Index global=patch.original[origin[i]];
            if(partition.fixed[global]) mapping[i]=shared[global];
            else {
                mapping[i]=static_cast<Index>(output.points.size());
                output.points.push_back(local.points[i]);
                origins.push_back(global);
            }
        }
        for(Face f:local.faces) {
            for(Index& v:f.v) v=mapping[v];
            output.faces.push_back(f);
        }
    }
    return output;
}


} // namespace cpplib::qtaim::face_qem_detail
