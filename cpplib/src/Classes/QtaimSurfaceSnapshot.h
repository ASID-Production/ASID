// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <atomic>
#include <bit>
#include <filesystem>
#include <fstream>
#include <sstream>
#include "QtaimIndependentBasins.h"

namespace cpplib::qtaim {
struct SnapshotAtom {StableAtomId atom;uint32_t element;SurfacePoint position;};
struct SnapshotMetadata {
    double alpha=0,hm=.5,he=.5,max_scaled_flux=0;
    uint64_t iteration=0,evaluations=0;
    std::string provenance;
};
struct SurfaceSnapshot {
    IndependentBasins surface;
    geometry::Cell<double> cell;
    std::vector<SnapshotAtom> atoms;
    SnapshotMetadata metadata;
};
struct SnapshotReadLimits {
    uint64_t max_bytes=256*1024*1024,max_vertices=5000000,max_triangles=20000000,max_basins=1000000;
};
namespace snapshot_detail {
inline constexpr std::array<char,8> magic{'Q','T','A','I','M','S','F','\0'};
inline uint64_t checksum(std::span<const uint8_t> bytes) {
    uint64_t h=14695981039346656037ull;for(auto b:bytes){h^=b;h*=1099511628211ull;}return h;
}
struct Writer {
    std::vector<uint8_t> data;
    void u64(uint64_t x){for(size_t i=0;i<8;++i)data.push_back(uint8_t(x>>(i*8)));}
    void u32(uint32_t x){for(size_t i=0;i<4;++i)data.push_back(uint8_t(x>>(i*8)));}
    void real(double x){static_assert(sizeof(double)==8&&std::numeric_limits<double>::is_iec559);u64(std::bit_cast<uint64_t>(x));}
    void point(const SurfacePoint& p){for(size_t k=0;k<3;++k)real(p[k]);}
    void text(const std::string& s){u64(s.size());data.insert(data.end(),s.begin(),s.end());}
};
struct Reader {
    std::span<const uint8_t> data;size_t offset=0;
    void need(uint64_t n)const {if(n>data.size()-offset)throw std::runtime_error("QTAIM snapshot: truncated data");}
    uint64_t integer(size_t n){need(n);uint64_t x=0;for(size_t i=0;i<n;++i)x|=uint64_t(data[offset++])<<(8*i);return x;}
    uint64_t u64(){return integer(8);}uint32_t u32(){return uint32_t(integer(4));}
    double real(){const double x=std::bit_cast<double>(u64());if(!std::isfinite(x))throw std::runtime_error("QTAIM snapshot: nonfinite value");return x;}
    SurfacePoint point(){const double x=real(),y=real(),z=real();return {x,y,z};}
    std::string text(){const auto n=u64();if(n>1024*1024)throw std::runtime_error("QTAIM snapshot: oversized provenance");need(n);std::string s(reinterpret_cast<const char*>(data.data()+offset),size_t(n));offset+=size_t(n);return s;}
};
inline void validateMetadata(const SnapshotMetadata& m) {
    if(!std::isfinite(m.alpha)||m.alpha<0||m.alpha>1||!std::isfinite(m.hm)||m.hm<=0||!std::isfinite(m.he)||m.he<=0||
       !std::isfinite(m.max_scaled_flux)||m.max_scaled_flux<0||m.provenance.size()>1024*1024)throw std::invalid_argument("QTAIM snapshot: invalid metadata");
}
inline void validateAtoms(const IndependentTopology& top,std::span<const SnapshotAtom> atoms) {
    if(atoms.size()!=top.shells.size())throw std::invalid_argument("QTAIM snapshot: atom count mismatch");
    for(size_t i=0;i<atoms.size();++i){const auto& a=atoms[i];if(a.atom!=top.shells[i].atom||a.element==0)throw std::invalid_argument("QTAIM snapshot: atom identity mismatch");
        for(size_t k=0;k<3;++k)if(!std::isfinite(a.position[k])||a.position[k]!=top.shells[i].nucleus[k])throw std::invalid_argument("QTAIM snapshot: nucleus mismatch");}
}
inline void validateCell(const geometry::Matrix<double>& matrix) {
    const auto determinant = matrix.Det();
    if (!std::isfinite(determinant) || determinant <= 0.)
        throw std::runtime_error("QTAIM snapshot: invalid cell");
    (void)matrix.Invert();
}
}

// Version 1: little-endian integers and IEEE binary64, angstrom coordinates.
// Connectivity is saved; CSR adjacency and geometric/field caches are rebuilt.
inline void writeSurfaceSnapshot(std::ostream& out,const SurfaceSnapshot& snapshot) {
    using namespace snapshot_detail;validateMetadata(snapshot.metadata);const auto& t=snapshot.surface.topology();validateAtoms(t,snapshot.atoms);Writer w;
    validateCell(snapshot.cell.fracToCart());
    w.text(snapshot.metadata.provenance);for(size_t k=0;k<9;++k)w.real(snapshot.cell.fracToCart()[k]);
    for(double x:{snapshot.metadata.alpha,snapshot.metadata.hm,snapshot.metadata.he,snapshot.metadata.max_scaled_flux})w.real(x);
    w.u64(snapshot.metadata.iteration);w.u64(snapshot.metadata.evaluations);w.u64(t.source_generation);w.u64(t.frame);w.u64(t.generation);
    w.u64(t.shells.size());w.u64(t.origins.size());w.u64(t.triangles.size());
    for(const auto& a:snapshot.atoms){w.u64(a.atom);w.u32(a.element);w.point(a.position);}
    for(const auto& s:t.shells){w.u64(s.atom);w.point(s.nucleus);w.u64(s.first_vertex);w.u64(s.end_vertex);w.u64(s.first_triangle);w.u64(s.end_triangle);}
    for(size_t i=0;i<t.origins.size();++i){w.point(snapshot.surface.positions()[i]);w.real(t.target_spacing[i]);w.u32(t.origins[i].vertex);for(auto x:t.origins[i].shift)w.u32(std::bit_cast<uint32_t>(x));}
    for(const auto& tri:t.triangles){for(auto v:tri.vertices)w.u32(v);w.u32(tri.source_triangle);}
    Writer header;header.u32(1);header.u64(w.data.size());header.u64(checksum(w.data));
    out.write(magic.data(),magic.size());out.write(reinterpret_cast<const char*>(header.data.data()),std::streamsize(header.data.size()));out.write(reinterpret_cast<const char*>(w.data.data()),std::streamsize(w.data.size()));
    if(!out)throw std::runtime_error("QTAIM snapshot: write failed");
}
inline SurfaceSnapshot readSurfaceSnapshot(std::istream& in,const SnapshotReadLimits& limits={}) {
    using namespace snapshot_detail;std::array<char,8> prefix{};std::array<uint8_t,20> header{};
    if(!in.read(prefix.data(),prefix.size())||prefix!=magic||!in.read(reinterpret_cast<char*>(header.data()),header.size()))throw std::runtime_error("QTAIM snapshot: invalid header");
    Reader h{header};if(h.u32()!=1)throw std::runtime_error("QTAIM snapshot: unsupported version");const auto bytes=h.u64(),hash=h.u64();
    if(bytes>limits.max_bytes||bytes>std::numeric_limits<size_t>::max()||bytes>uint64_t(std::numeric_limits<std::streamsize>::max()))throw std::runtime_error("QTAIM snapshot: payload limit exceeded");
    std::vector<uint8_t> payload(size_t(bytes),uint8_t{0});
    if(!in.read(reinterpret_cast<char*>(payload.data()),std::streamsize(bytes))||in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("QTAIM snapshot: invalid payload length");
    if(checksum(payload)!=hash)throw std::runtime_error("QTAIM snapshot: checksum mismatch");Reader r{payload};SnapshotMetadata metadata;metadata.provenance=r.text();
    std::array<double,9> matrix;for(auto& x:matrix)x=r.real();const geometry::Matrix<double> cart(matrix);
    validateCell(cart);const geometry::Cell<double> cell(cart);
    metadata.alpha=r.real();metadata.hm=r.real();metadata.he=r.real();metadata.max_scaled_flux=r.real();metadata.iteration=r.u64();metadata.evaluations=r.u64();validateMetadata(metadata);
    auto top=std::make_shared<IndependentTopology>();top->source_generation=r.u64();top->frame=r.u64();top->generation=r.u64();const auto basins=r.u64(),vertices=r.u64(),triangles=r.u64();
    if(!basins||!vertices||!triangles||basins>limits.max_basins||vertices>limits.max_vertices||triangles>limits.max_triangles||vertices>=invalid_surface_index||triangles>=invalid_surface_index)
        throw std::runtime_error("QTAIM snapshot: mesh limits exceeded");
    // Division guards allocation and arithmetic before constructing any mesh arrays.
    if(basins>(r.data.size()-r.offset)/100||vertices>(r.data.size()-r.offset)/48||triangles>(r.data.size()-r.offset)/16)
        throw std::runtime_error("QTAIM snapshot: impossible mesh counts");
    r.need(basins*100+vertices*48+triangles*16);
    std::vector<SnapshotAtom> atoms;atoms.reserve(size_t(basins));
    for(size_t i=0;i<basins;++i){const auto id=r.u64();const auto element=r.u32();atoms.push_back({id,element,r.point()});}
    top->shells.reserve(size_t(basins));size_t next_vertex=0,next_triangle=0;
    for(size_t i=0;i<basins;++i){IndependentShell s;s.atom=r.u64();s.nucleus=r.point();const auto first=r.u64(),last=r.u64(),start=r.u64(),end=r.u64();
        if(first!=next_vertex||start!=next_triangle||last<=first||last>vertices||end<=start||end>triangles)throw std::runtime_error("QTAIM snapshot: invalid shell ranges");
        s.first_vertex=size_t(first);s.end_vertex=size_t(last);s.first_triangle=size_t(start);s.end_triangle=size_t(end);top->shells.push_back(s);next_vertex=size_t(last);next_triangle=size_t(end);}
    if(next_vertex!=vertices||next_triangle!=triangles)throw std::runtime_error("QTAIM snapshot: incomplete shells");
    std::vector<SurfacePoint> positions;positions.reserve(size_t(vertices));top->origins.reserve(size_t(vertices));top->target_spacing.reserve(size_t(vertices));top->owners.resize(size_t(vertices));
    for(size_t i=0;i<vertices;++i){positions.push_back(r.point());top->target_spacing.push_back(r.real());PeriodicVertexRef ref;ref.vertex=r.u32();for(auto& x:ref.shift)x=std::bit_cast<int32_t>(r.u32());top->origins.push_back(ref);}
    top->triangles.reserve(size_t(triangles));
    for(size_t i=0;i<triangles;++i){IndependentTriangle t;for(auto& v:t.vertices){v=r.u32();if(v>=vertices)throw std::runtime_error("QTAIM snapshot: invalid vertex index");}t.source_triangle=r.u32();top->triangles.push_back(t);}
    if(r.offset!=payload.size())throw std::runtime_error("QTAIM snapshot: unexpected data");
    for(size_t b=0;b<top->shells.size();++b){const auto& s=top->shells[b];for(size_t i=s.first_vertex;i<s.end_vertex;++i)top->owners[i]=independent_detail::index(b);}
    validateAtoms(*top,atoms);independent_detail::adjacency(*top);
    return {IndependentBasins(std::move(top),std::move(positions)),cell,std::move(atoms),std::move(metadata)};
}
inline SurfaceSnapshot loadSurfaceSnapshot(const std::filesystem::path& path,const SnapshotReadLimits& limits={}) {
    std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("QTAIM snapshot: cannot open file");return readSurfaceSnapshot(in,limits);
}
inline void saveSurfaceSnapshot(const std::filesystem::path& path,const SurfaceSnapshot& snapshot) {
    static std::atomic_uint64_t serial{0};
    std::filesystem::path temporary_directory;
    do {
        temporary_directory = path.parent_path() /
            (".qtaim-snapshot-" + std::to_string(serial.fetch_add(1, std::memory_order_relaxed)));
    } while (!std::filesystem::create_directory(temporary_directory));
    const auto temporary_file = temporary_directory / "snapshot";
    const auto cleanup = [&] {
        std::error_code ignored;
        std::filesystem::remove(temporary_file, ignored);
        std::filesystem::remove(temporary_directory, ignored);
    };
    try {
        std::ofstream out(temporary_file, std::ios::binary);
        if (!out) throw std::runtime_error("QTAIM snapshot: cannot create temporary file");
        writeSurfaceSnapshot(out, snapshot);
        out.close();
        if (!out) throw std::runtime_error("QTAIM snapshot: close failed");
        // A hard link publishes the complete file and fails if the name exists.
        std::filesystem::create_hard_link(temporary_file, path);
    } catch (...) {
        cleanup();
        throw;
    }
    cleanup();
}
} // namespace cpplib::qtaim
