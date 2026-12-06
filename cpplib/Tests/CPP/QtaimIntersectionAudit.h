// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../../src/Classes/QtaimRelaxation.h"
// Diagnostic audit of complete saved/publication snapshots. No repair, field
// evaluations, set/map, or unordered containers. Also checks adjacent triangles.
namespace qtaim_audit {
using namespace cpplib;using namespace cpplib::qtaim;
using V=SurfacePoint;
struct Pair {SurfaceIndex first,second;LatticeShift shift;auto operator<=>(const Pair&)const=default;};
struct Scan {std::vector<Pair> contacts;size_t candidate_pairs=0,adjacent_contacts=0;double seconds=0;bool limited=false;};
inline V translate(const geometry::Cell<double>& cell,const LatticeShift& s){return cell.fracToCart()*V{double(s[0]),double(s[1]),double(s[2])};}
inline bool adjacentExcess(const std::array<V,3>& a,const std::array<V,3>& b,const V& na,const V& nb,const std::array<size_t,3>& common,size_t count){
    const double eps=1e-9;const auto v=a[common[0]];
    if(V::Vector(na,nb).r()>1e-9){
        if(count>=2)return false;
        auto endpoint=[&](const auto& t,const V& normal,V& direction){std::array<size_t,2> ids{};size_t n=0;for(size_t k=0;k<3;++k)if((t[k]-v).r()>eps){if(n==2)return false;ids[n++]=k;}if(n!=2)return false;
            const auto i=ids[0],j=ids[1];const double x=V::Scalar(t[i]-v,normal),y=V::Scalar(t[j]-v,normal);
            if(x*y>0&&std::min(std::abs(x),std::abs(y))>eps)return false;if(std::abs(x-y)<1e-15)return false;
            double f=x/(x-y);if(f< -1e-8||f>1+1e-8)return false;f=std::clamp(f,0.,1.);direction=t[i]+(t[j]-t[i])*f-v;return true;};
        V x,y;return endpoint(a,nb,x)&&endpoint(b,na,y)&&V::Scalar(x,y)>eps*eps;
    }
    if(count>=3)return true;
    using P=std::array<double,2>;size_t drop=0;for(size_t k=1;k<3;++k)if(std::abs(na[k])>std::abs(na[drop]))drop=k;
    auto p2=[&](V p){P r;size_t j=0;for(size_t k=0;k<3;++k)if(k!=drop)r[j++]=p[k];return r;};
    auto orient=[](P a,P b,P c){return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);};
    std::array<P,16> poly{},next{};std::array<P,3> clip{p2(b[0]),p2(b[1]),p2(b[2])};size_t n=3;for(size_t k=0;k<3;++k)poly[k]=p2(a[k]);if(orient(clip[0],clip[1],clip[2])<0)std::swap(clip[1],clip[2]);
    for(size_t edge=0;edge<3&&n;++edge){size_t m=0;const auto u=clip[edge],w=clip[(edge+1)%3];auto x=poly[n-1];double dx=orient(u,w,x);
        for(size_t k=0;k<n;++k){const auto y=poly[k];const double dy=orient(u,w,y);if((dx>=0)!=(dy>=0)){const double den=dx-dy;if(std::abs(den)>1e-30){const double f=dx/den;next[m++]={x[0]+f*(y[0]-x[0]),x[1]+f*(y[1]-x[1])};}}if(dy>=0)next[m++]=y;x=y;dx=dy;}poly=next;n=m;}
    const auto u=p2(a[common[0]]);for(size_t i=0;i<n;++i){const auto p=poly[i];double d;
        if(count==1)d=(p[0]-u[0])*(p[0]-u[0])+(p[1]-u[1])*(p[1]-u[1]);
        else{const auto w=p2(a[common[1]]);const double dx=w[0]-u[0],dy=w[1]-u[1],den=dx*dx+dy*dy;const double f=den>0?std::clamp(((p[0]-u[0])*dx+(p[1]-u[1])*dy)/den,0.,1.):0.;d=(p[0]-u[0]-f*dx)*(p[0]-u[0]-f*dx)+(p[1]-u[1]-f*dy)*(p[1]-u[1]-f*dy);}
        if(d>1e-16)return true;
    }return false;
}
inline Scan scan(const SurfaceState& state,size_t budget=10000000){
    const auto started=std::chrono::steady_clock::now();Scan result;const auto& top=*state.topology();const auto inv=state.cell().cartToFrac();
    struct Triangle {std::array<V,3> p;V lo,hi,normal;};std::vector<Triangle> triangles(top.triangles.size());double longest=0;
    for(size_t i=0;i<triangles.size();++i){auto& t=triangles[i];for(size_t k=0;k<3;++k)t.p[k]=state.position(top.triangles[i].vertices[k]);
        for(size_t k=0;k<3;++k){t.lo[k]=std::min({t.p[0][k],t.p[1][k],t.p[2][k]});t.hi[k]=std::max({t.p[0][k],t.p[1][k],t.p[2][k]});longest=std::max(longest,(t.p[k]-t.p[(k+1)%3]).r());}
        t.normal=V::Vector(t.p[1]-t.p[0],t.p[2]-t.p[0]);if(t.normal.r()>0)t.normal=t.normal/t.normal.r();}
    auto finish=[&](){result.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();return result;};
    if(!(longest>0)){result.limited=true;return finish();}
    using Bucket=std::array<int64_t,3>;struct Entry {Bucket key;SurfaceIndex triangle;LatticeShift placement;auto operator<=>(const Entry&)const=default;};
    Bucket counts;for(size_t k=0;k<3;++k){double length=0;for(size_t j=0;j<3;++j)length+=inv[k*3+j]*inv[k*3+j];counts[k]=int64_t(std::clamp(std::floor(1/(longest*std::sqrt(length))),1.,512.));}
    std::vector<Entry> entries;entries.reserve(4*triangles.size());
    for(size_t i=0;i<triangles.size();++i){std::array<V,3> f;for(size_t k=0;k<3;++k)f[k]=inv*triangles[i].p[k];Bucket lo,hi;
        for(size_t k=0;k<3;++k){const double a=std::floor(std::min({f[0][k],f[1][k],f[2][k]})*counts[k]-1e-10),b=std::floor(std::max({f[0][k],f[1][k],f[2][k]})*counts[k]+1e-10);
            if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a)>1e9||std::abs(b)>1e9||b-a>4){result.limited=true;return finish();}lo[k]=int64_t(a);hi[k]=int64_t(b);}
        for(int64_t x=lo[0];x<=hi[0];++x)for(int64_t y=lo[1];y<=hi[1];++y)for(int64_t z=lo[2];z<=hi[2];++z){if(entries.size()>=budget){result.limited=true;return finish();}const Bucket raw{x,y,z};Entry e;e.triangle=SurfaceIndex(i);
            for(size_t k=0;k<3;++k){const auto image=int64_t(std::floor(double(raw[k])/counts[k]));e.key[k]=raw[k]-image*counts[k];e.placement[k]=int32_t(-image);}entries.push_back(e);}}
    std::sort(entries.begin(),entries.end());std::vector<Pair> pairs;pairs.reserve(12*triangles.size());
    for(size_t begin=0;begin<entries.size();){size_t end=begin+1;while(end<entries.size()&&entries[end].key==entries[begin].key)++end;
        for(size_t i=begin;i<end;++i)for(size_t j=i+1;j<end;++j){auto a=entries[i],b=entries[j];if(a.triangle>b.triangle)std::swap(a,b);auto shift=subtractShift(b.placement,a.placement);
            if(a.triangle==b.triangle){if(shift==LatticeShift{})continue;if(shift<LatticeShift{})shift=subtractShift({},shift);}
            const auto d=translate(state.cell(),shift);const auto& ta=triangles[a.triangle];const auto& tb=triangles[b.triangle];bool overlap=true;
            for(size_t k=0;k<3;++k)if(ta.lo[k]>tb.hi[k]+d[k]+1e-9||tb.lo[k]+d[k]>ta.hi[k]+1e-9){overlap=false;break;}if(!overlap)continue;
            if(pairs.size()>=budget){result.limited=true;return finish();}pairs.push_back({a.triangle,b.triangle,shift});}
        begin=end;}
    std::sort(pairs.begin(),pairs.end());pairs.erase(std::unique(pairs.begin(),pairs.end()),pairs.end());result.candidate_pairs=pairs.size();
    for(auto pair:pairs){const auto& ta=top.triangles[pair.first];const auto& tb=top.triangles[pair.second];std::array<size_t,3> common{};size_t count=0;
        for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j)if(ta.vertices[i].vertex==tb.vertices[j].vertex&&ta.vertices[i].shift==mesh_detail::add(tb.vertices[j].shift,pair.shift)){common[count++]=i;break;}
        const auto& a=triangles[pair.first];const auto& b=triangles[pair.second];auto bp=b.p;const auto delta=translate(state.cell(),pair.shift);for(auto& p:bp)p+=delta;
        const bool crossed=count?adjacentExcess(a.p,bp,a.normal,b.normal,common,count):relaxation_detail::intersects(a.p,bp);
        if(crossed){result.contacts.push_back(pair);result.adjacent_contacts+=count>0;}}
    return finish();
}
} // namespace qtaim_audit
