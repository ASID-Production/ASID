// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#include "QtaimSurface.h"

namespace cpplib::qtaim::regular_grid {
using P=std::array<double,2>;
using Triangle=std::array<size_t,3>;
using Edge=std::pair<size_t,size_t>;
struct Options {double hm=.5,minimum_spacing=1e-5;size_t maximum_vertices=20000,maximum_candidates=2000000;};
struct Result {
    std::vector<SurfacePoint> points;
    std::vector<Triangle> triangles;
    size_t boundary_vertices=0,lattice_vertices=0,regular_triangles=0,center_vertices=0,nonconvex_regions=0,component_bridges=0;
};
inline Edge edge(size_t a,size_t b){return std::minmax(a,b);}
inline P sub(P a,P b){return {a[0]-b[0],a[1]-b[1]};}
inline double distance2(P a,P b){auto d=sub(a,b);return d[0]*d[0]+d[1]*d[1];}
inline long double turn(P a,P b,P c){return (static_cast<long double>(b[0])-a[0])*(static_cast<long double>(c[1])-a[1])-(static_cast<long double>(b[1])-a[1])*(static_cast<long double>(c[0])-a[0]);}
class Builder {
    Options o;Result result;std::vector<P> xy;SurfacePoint origin,ex,ey;double eps=1e-10;
    std::vector<Edge> edges;
    bool same(P a,P b)const{return distance2(a,b)<=eps*eps;}
    bool on(P p,P a,P b)const {const auto d=sub(b,a),v=sub(p,a);return std::abs(turn(a,b,p))<=eps*std::hypot(d[0],d[1])&&v[0]*d[0]+v[1]*d[1]>=-eps*eps&&v[0]*d[0]+v[1]*d[1]<=distance2(a,b)+eps*eps;}
    bool crossing(P a,P b,P c,P d)const {const auto x=turn(a,b,c),y=turn(a,b,d),u=turn(c,d,a),v=turn(c,d,b);return ((x>0&&y<0)||(x<0&&y>0))&&((u>0&&v<0)||(u<0&&v>0));}
    double area(const std::vector<size_t>& p)const {long double a=0;for(size_t j=0;j<p.size();++j)a+=turn({0,0},xy[p[j]],xy[p[(j+1)%p.size()]]);return double(a/2);}
    P center(const std::vector<size_t>& p)const {long double a=0,x=0,y=0;for(size_t j=0;j<p.size();++j){auto u=xy[p[j]],v=xy[p[(j+1)%p.size()]];const auto w=turn({0,0},u,v);a+=w;x+=(u[0]+v[0])*w;y+=(u[1]+v[1])*w;}if(std::abs(a)>eps*eps)return {double(x/(3*a)),double(y/(3*a))};P q{};for(auto i:p){q[0]+=xy[i][0]/p.size();q[1]+=xy[i][1]/p.size();}return q;}
    bool inside(P q,const std::vector<size_t>& p,bool strict=true)const {bool yes=false;for(size_t j=0;j<p.size();++j){const auto a=xy[p[j]],b=xy[p[(j+1)%p.size()]];if(on(q,a,b))return !strict;if((a[1]>q[1])!=(b[1]>q[1])){const double x=a[0]+(q[1]-a[1])*(b[0]-a[0])/(b[1]-a[1]);if(x>q[0])yes=!yes;}}return yes;}
    bool visible(size_t a,size_t b,const std::vector<size_t>& p)const {
        if(a==b||same(xy[a],xy[b]))return false;
        for(auto v:p)if(v!=a&&v!=b&&!same(xy[v],xy[a])&&!same(xy[v],xy[b])&&on(xy[v],xy[a],xy[b]))return false;
        for(size_t j=0;j<p.size();++j){auto c=p[j],d=p[(j+1)%p.size()];if(c==a||c==b||d==a||d==b)continue;if(crossing(xy[a],xy[b],xy[c],xy[d]))return false;}
        return inside({(xy[a][0]+xy[b][0])/2,(xy[a][1]+xy[b][1])/2},p);
    }
    size_t insert(P p){
        for(size_t i=0;i<xy.size();++i)if(same(p,xy[i]))return i;
        if(xy.size()>=o.maximum_vertices)throw std::length_error("QTAIM: regular-grid face vertex budget exceeded");
        const size_t i=xy.size();xy.push_back(p);result.points.push_back(origin+ex*p[0]+ey*p[1]);return i;
    }
    void triangle(size_t a,size_t b,size_t c){const auto orientation=turn(xy[a],xy[b],xy[c]);if(orientation<=eps*eps)throw std::runtime_error("QTAIM: nonpositive regular-grid triangle");result.triangles.push_back({a,b,c});}
    bool convex(const std::vector<size_t>& p)const {auto ids=p;std::sort(ids.begin(),ids.end());if(std::adjacent_find(ids.begin(),ids.end())!=ids.end())return false;for(size_t j=0;j<p.size();++j)if(turn(xy[p[j]],xy[p[(j+1)%p.size()]],xy[p[(j+2)%p.size()]])<-eps*(std::sqrt(distance2(xy[p[j]],xy[p[(j+1)%p.size()]]))+std::sqrt(distance2(xy[p[(j+1)%p.size()]],xy[p[(j+2)%p.size()]]))))return false;return true;}
    void fill(std::vector<size_t> p,size_t depth=0){
        if(depth>o.maximum_vertices)throw std::length_error("QTAIM: regular-grid polygon recursion budget exceeded");
        if(p.size()<3||area(p)<=eps*eps)return;
        if(p.size()==3){triangle(p[0],p[1],p[2]);return;}
        if(p.size()==4){const bool a=visible(p[0],p[2],p),b=visible(p[1],p[3],p);
            if(a&&(!b||distance2(xy[p[0]],xy[p[2]])<=distance2(xy[p[1]],xy[p[3]]))){triangle(p[0],p[1],p[2]);triangle(p[0],p[2],p[3]);return;}
            if(b){triangle(p[1],p[2],p[3]);triangle(p[1],p[3],p[0]);return;}}
        const auto c=center(p);
        if(p.size()>=5&&convex(p)){
            bool clear=inside(c,p);for(size_t j=0;j<p.size();++j){const auto a=xy[p[j]],b=xy[p[(j+1)%p.size()]];clear&=std::abs(turn(a,b,c))>o.minimum_spacing*std::sqrt(distance2(a,b));}
            if(clear){const auto n=xy.size(),mid=insert(c);result.center_vertices+=xy.size()>n;for(size_t j=0;j<p.size();++j)triangle(p[j],p[(j+1)%p.size()],mid);return;}}
        ++result.nonconvex_regions;
        std::vector<std::pair<double,size_t>> candidates;for(size_t j=0;j<p.size();++j)candidates.push_back({distance2(xy[p[j]],c),j});std::sort(candidates.begin(),candidates.end());
        for(auto [distance,index]:candidates){std::vector<size_t> ordered;for(size_t j=0;j<p.size();++j)ordered.push_back(p[(index+j)%p.size()]);std::vector<size_t> cuts{1};
            for(size_t j=2;j+1<ordered.size();++j)if(visible(ordered[0],ordered[j],ordered))cuts.push_back(j);cuts.push_back(ordered.size()-1);if(cuts.size()==2)continue;
            for(size_t j=1;j<cuts.size();++j){std::vector<size_t> part{ordered[0]};part.insert(part.end(),ordered.begin()+cuts[j-1],ordered.begin()+cuts[j]+1);fill(std::move(part),depth+1);}return;
        }
        // Safe ear fallback for weakly simple contours containing a doubled
        // bridge or dangling lattice vertex. Never discard boundary samples.
        for(auto [distance,index]:candidates){const auto a=p[(index+p.size()-1)%p.size()],b=p[index],c=p[(index+1)%p.size()];
            if(turn(xy[a],xy[b],xy[c])<=eps*eps||!visible(a,c,p))continue;bool blocked=false;
            for(auto v:p){if(v==a||v==b||v==c||same(xy[v],xy[a])||same(xy[v],xy[b])||same(xy[v],xy[c]))continue;
                if(turn(xy[a],xy[b],xy[v])>=-eps*eps&&turn(xy[b],xy[c],xy[v])>=-eps*eps&&turn(xy[c],xy[a],xy[v])>=-eps*eps){blocked=true;break;}}
            if(blocked)continue;triangle(a,b,c);p.erase(p.begin()+index);fill(std::move(p),depth+1);return;
        }
        throw std::runtime_error("QTAIM: regular-grid transition polygon could not be partitioned");
    }
    void graphEdge(size_t a,size_t b){if(a!=b)edges.push_back(edge(a,b));}
    bool graphVisible(size_t a,size_t b)const {
        for(size_t v=0;v<xy.size();++v)if(v!=a&&v!=b&&on(xy[v],xy[a],xy[b]))return false;
        for(auto [c,d]:edges)if(c!=a&&c!=b&&d!=a&&d!=b&&(crossing(xy[a],xy[b],xy[c],xy[d])||on(xy[c],xy[a],xy[b])||on(xy[d],xy[a],xy[b])))return false;return true;
    }
    void connectComponents(){
        std::vector<size_t> parent(xy.size());std::iota(parent.begin(),parent.end(),0);auto root=[&](size_t i){while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}return i;};
        for(auto [a,b]:edges){a=root(a);b=root(b);parent[b]=a;}
        for(size_t round=0;round<xy.size();++round){const auto outer=root(0);bool missing=false;double best=INFINITY;Edge selected{0,0};
            for(size_t a=0;a<xy.size();++a)if(root(a)!=outer){missing=true;for(size_t b=0;b<xy.size();++b)if(root(b)==outer){const double distance=distance2(xy[a],xy[b]);if(distance<best&&graphVisible(a,b)){best=distance;selected={a,b};}}}
            if(!missing)return;if(!std::isfinite(best))throw std::runtime_error("QTAIM: disconnected regular-grid component has no visible bridge");
            graphEdge(selected.first,selected.second);parent[root(selected.first)]=root(selected.second);++result.component_bridges;
        }
    }
    void walkFaces(){
        std::sort(edges.begin(),edges.end());edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
        struct Half {size_t a,b;};std::vector<Half> halves;std::vector<size_t> offsets(xy.size()+1),out;
        for(auto [a,b]:edges){halves.push_back({a,b});halves.push_back({b,a});++offsets[a+1];++offsets[b+1];}
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());out.resize(halves.size());auto cursor=offsets;
        for(size_t i=0;i<halves.size();++i)out[cursor[halves[i].a]++]=i;
        for(size_t v=0;v<xy.size();++v)std::sort(out.begin()+offsets[v],out.begin()+offsets[v+1],[&](size_t a,size_t b){const auto x=sub(xy[halves[a].b],xy[v]),y=sub(xy[halves[b].b],xy[v]);const auto ax=std::atan2(x[1],x[0]),ay=std::atan2(y[1],y[0]);return ax!=ay?ax<ay:a<b;});
        std::vector<size_t> position(halves.size()),next(halves.size());for(size_t i=0;i<out.size();++i)position[out[i]]=i;
        for(size_t i=0;i<halves.size();++i){const auto v=halves[i].b,k=position[i^1];next[i]=out[k==offsets[v]?offsets[v+1]-1:k-1];}
        std::vector<uint8_t> visited(halves.size());for(size_t seed=0;seed<halves.size();++seed)if(!visited[seed]){std::vector<size_t> polygon;size_t current=seed;
            do{if(visited[current])throw std::runtime_error("QTAIM: regular-grid face walk is not a cycle");visited[current]=1;polygon.push_back(halves[current].a);current=next[current];}while(current!=seed);
            if(area(polygon)>eps*eps)fill(std::move(polygon));}
    }
    void verify(){
        std::vector<size_t> boundary(result.boundary_vertices);std::iota(boundary.begin(),boundary.end(),0);long double total=0;std::vector<uint8_t> used(xy.size());
        std::vector<std::pair<Edge,int>> uses;for(const auto& t:result.triangles){total+=turn(xy[t[0]],xy[t[1]],xy[t[2]])/2;for(auto v:t)used[v]=1;for(size_t j=0;j<3;++j){const auto a=t[j],b=t[(j+1)%3];uses.push_back({edge(a,b),a<b?1:-1});}}
        if(std::abs(double(total)-area(boundary))>1e-8*std::max(1.,area(boundary)))throw std::runtime_error("QTAIM: regular-grid face coverage mismatch");
        if(std::find(used.begin(),used.end(),uint8_t{0})!=used.end())throw std::runtime_error("QTAIM: regular-grid face contains an unused point");
        std::vector<Edge> border;for(size_t j=0;j<boundary.size();++j)border.push_back(edge(j,(j+1)%boundary.size()));std::sort(border.begin(),border.end());std::sort(uses.begin(),uses.end());
        for(size_t i=0;i<uses.size();){size_t j=i;int sign=0;while(j<uses.size()&&uses[j].first==uses[i].first)sign+=uses[j++].second;const bool b=std::binary_search(border.begin(),border.end(),uses[i].first);
            if((b&&(j-i!=1))||(!b&&(j-i!=2||sign)))throw std::runtime_error("QTAIM: regular-grid face edge incidence mismatch");i=j;}
        for(const auto& t:result.triangles){bool regular=true;for(auto v:t)regular&=v>=result.boundary_vertices&&v<result.boundary_vertices+result.lattice_vertices;
            for(size_t j=0;j<3;++j)regular&=std::abs(std::sqrt(distance2(xy[t[j]],xy[t[(j+1)%3]]))-o.hm)<1e-8*o.hm;if(regular)++result.regular_triangles;}
    }
public:
    Builder(const std::vector<SurfacePoint>& boundary,const Options& options):o(options){
        if(boundary.size()<3||!std::isfinite(o.hm)||o.hm<=0||!std::isfinite(o.minimum_spacing)||o.minimum_spacing<=0||o.maximum_vertices<boundary.size())throw std::invalid_argument("QTAIM: invalid regular-grid face input");
        result.points=boundary;result.boundary_vertices=boundary.size();origin=boundary.front();SurfacePoint normal;
        for(size_t i=0;i<boundary.size();++i)normal+=SurfacePoint::Vector(boundary[i]-origin,boundary[(i+1)%boundary.size()]-origin);
        if(!(normal.r()>0))throw std::runtime_error("QTAIM: degenerate regular-grid face");normal=normal/normal.r();
        for(auto p:boundary)if((p-origin).r()>ex.r())ex=p-origin;ex=ex/ex.r();ey=SurfacePoint::Vector(normal,ex);
        double extent=0;for(auto p:boundary){const auto d=p-origin;xy.push_back({SurfacePoint::Scalar(d,ex),SurfacePoint::Scalar(d,ey)});extent=std::max(extent,d.r());}
        eps=std::max(1e-12*std::max(1.,extent),o.minimum_spacing*1e-4);
    }
    Result run(){
        const size_t n=result.boundary_vertices;std::vector<size_t> contour(n);std::iota(contour.begin(),contour.end(),0);
        for(size_t j=0;j<n;++j){if(turn(xy[j],xy[(j+1)%n],xy[(j+2)%n])<-eps*(std::sqrt(distance2(xy[j],xy[(j+1)%n]))+std::sqrt(distance2(xy[(j+1)%n],xy[(j+2)%n]))))throw std::invalid_argument("QTAIM: initial regular-grid boundary must be convex");graphEdge(j,(j+1)%n);}
        // Erode the convex face by hm/3 before allocating/scanning a lattice.
        std::vector<P> inset=xy;const double margin=o.hm/3;
        for(size_t j=0;j<n&&!inset.empty();++j){const auto a=xy[j],b=xy[(j+1)%n];const double limit=margin*std::sqrt(distance2(a,b));std::vector<P> next;auto x=inset.back();long double dx=turn(a,b,x)-limit;
            for(auto y:inset){const long double dy=turn(a,b,y)-limit;if((dx>=0)!=(dy>=0)){const double f=double(dx/(dx-dy));next.push_back({x[0]+f*(y[0]-x[0]),x[1]+f*(y[1]-x[1])});}if(dy>=0)next.push_back(y);x=y;dx=dy;}inset=std::move(next);}
        struct Grid {int64_t row,column;size_t id;auto operator<=>(const Grid&)const=default;};std::vector<Grid> lattice;
        if(!inset.empty()){
            P low=inset[0],high=low;for(auto p:inset)for(size_t k=0;k<2;++k){low[k]=std::min(low[k],p[k]);high[k]=std::max(high[k],p[k]);}const auto phase=center(contour);const double dy=std::sqrt(3.)*.5*o.hm;
            const double first=std::ceil((low[1]-phase[1])/dy-1e-10),last=std::floor((high[1]-phase[1])/dy+1e-10);if(std::abs(first)>1e12||std::abs(last)>1e12)throw std::length_error("QTAIM: regular-grid lattice index overflow");size_t candidates=0;
            for(int64_t row=int64_t(first);row<=int64_t(last);++row){const double y=phase[1]+row*dy;const auto left=std::ceil((low[0]-phase[0])/o.hm-.5*row-1e-10),right=std::floor((high[0]-phase[0])/o.hm-.5*row+1e-10);
                if(std::abs(left)>1e12||std::abs(right)>1e12)throw std::length_error("QTAIM: regular-grid lattice index overflow");
                for(int64_t column=int64_t(left);column<=int64_t(right);++column){if(++candidates>o.maximum_candidates)throw std::length_error("QTAIM: regular-grid candidate budget exceeded");const P p{phase[0]+o.hm*(column+.5*row),y};bool valid=true;
                    for(size_t j=0;j<n;++j)if(turn(xy[j],xy[(j+1)%n],p)<margin*std::sqrt(distance2(xy[j],xy[(j+1)%n]))-eps*eps){valid=false;break;}
                    if(valid)lattice.push_back({row,column,insert(p)});
                }}
        }
        result.lattice_vertices=lattice.size();
        auto find=[&](int64_t row,int64_t column){auto it=std::lower_bound(lattice.begin(),lattice.end(),Grid{row,column,0});return it!=lattice.end()&&it->row==row&&it->column==column?it->id:SIZE_MAX;};
        for(auto p:lattice)for(auto d:std::array<std::array<int,2>,3>{{{0,1},{1,0},{1,-1}}}){const auto id=find(p.row+d[0],p.column+d[1]);if(id!=SIZE_MAX)graphEdge(p.id,id);}
        if(lattice.empty()){fill(contour);verify();return std::move(result);}
        for(size_t j=0;j<n;++j){size_t closest=lattice[0].id;double distance=distance2(xy[j],xy[closest]);for(auto p:lattice){const auto d=distance2(xy[j],xy[p.id]);if(d<distance){distance=d;closest=p.id;}}graphEdge(j,closest);}
        connectComponents();walkFaces();verify();return std::move(result);
    }
};
inline Result build(const std::vector<SurfacePoint>& boundary,const Options& options={}){return Builder(boundary,options).run();}
} // namespace cpplib::qtaim::regular_grid
