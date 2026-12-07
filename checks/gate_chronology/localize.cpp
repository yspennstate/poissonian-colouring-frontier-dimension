// Coupled nearest-predecessor forests in the unit square and an interior disk.
// All distance comparisons and exterior certificates are exact on a 30-bit lattice.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using U = uint64_t;
using Wide = __uint128_t;
constexpr int side = 1 << 30;
constexpr U infinity = std::numeric_limits<U>::max();
struct Point { int x, y; };
U square(int64_t a) { return U(a*a); }
U metric(Point a, Point b) { return square(a.x-b.x) + square(a.y-b.y); }
struct Choice {
    U dist = infinity;
    int id = -1;
    void add(U d, int i) {
        if (d < dist || (d == dist && i < id)) { dist = d; id = i; }
    }
};
struct Stream {
    U state;
    U next() {
        U z = (state += 0x9e3779b97f4a7c15ull);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
        return z ^ (z >> 31);
    }
};
struct Forest {
    std::vector<Point> points;
    std::vector<int> next, head, global_parent, local_parent;
    std::vector<uint8_t> inside, safe;
    int shift = 30, width = 1, inside_count = 0;
    Forest(int n): points(n), next(n), head(1,-1), global_parent(n,-1), local_parent(n,-1), inside(n), safe(n) {}
    void insert(int i) {
        int c = (points[i].y >> shift)*width + (points[i].x >> shift);
        next[i]=head[c]; head[c]=i;
    }
    void refine(int count) {
        if (int64_t(count) < 5LL*width*width) return;
        --shift;
        width *= 2;
        head.assign(size_t(width)*width,-1);
        for (int i=0; i<count; ++i) insert(i);
    }
    void query(int i, bool need_local, Choice& global, Choice& local) const {
        Point x=points[i];
        int cx=x.x >> shift, cy=x.y >> shift;
        auto scan = [&](int a,int b) {
            if (a<0 || b<0 || a>=width || b>=width) return;
            for (int j=head[b*width+a]; j!=-1; j=next[j]) {
                U d=metric(x,points[j]);
                global.add(d,j);
                if (need_local && inside[j]) local.add(d,j);
            }
        };
        for (int k=0; k<width; ++k) {
            int left=cx-k, right=cx+k, bottom=cy-k, top=cy+k;
            for (int a=std::max(0,left); a<=std::min(width-1,right); ++a) {
                scan(a,bottom); if (top!=bottom) scan(a,top);
            }
            for (int b=std::max(0,bottom+1); b<=std::min(width-1,top-1); ++b) {
                scan(left,b); if (right!=left) scan(right,b);
            }
            int gap=side;
            if (left>0) gap=std::min(gap,x.x-(left<<shift));
            if (right+1<width) gap=std::min(gap,((right+1)<<shift)-x.x);
            if (bottom>0) gap=std::min(gap,x.y-(bottom<<shift));
            if (top+1<width) gap=std::min(gap,((top+1)<<shift)-x.y);
            if (gap==side || (need_local?local.dist:global.dist)<square(gap)) return;
        }
    }
};
bool within_guard(U a, U b, U r2) {
    // sqrt(a) + sqrt(b) < radius, i.e. every exterior site is farther.
    if (a>=r2 || b>=r2-a) return false;
    U diff=r2-a-b;
    return Wide(diff)*diff > Wide(4)*a*b;
}
int main(int argc, char** argv) {
    if (argc!=4) return 2;
    int n=std::stoi(argv[1]), layout=std::stoi(argv[3]);
    U seed=std::stoull(argv[2]);
    if (n<1 || n>26000000 || (layout!=0 && layout!=1)) return 2;
    Stream rng{seed};
    constexpr int ring=128, radius=3*(side/8);
    Point o{layout ? radius+4096 : side/2, layout ? radius+4096 : side/2};
    U r2=square(radius);
    Forest f(n+ring);
    for (int i=0; i<ring; ++i) {
        double ang=2*std::acos(-1.0)*i/ring;
        Point p{o.x+int(std::llround((radius+1024)*std::cos(ang))),
                o.y+int(std::llround((radius+1024)*std::sin(ang)))};
        if (metric(p,o)<=r2 || p.x<0 || p.y<0 || p.x>=side || p.y>=side)
            throw std::runtime_error("exterior seed placement");
        f.points[i]=p; f.refine(i); f.insert(i);
    }
    for (int i=ring; i<n+ring; ++i) {
        Point p{int(rng.next()>>34),int(rng.next()>>34)};
        f.points[i]=p;
        U centre=metric(p,o);
        f.inside[i]=centre<r2;
        bool need_local=f.inside[i] && f.inside_count>0;
        f.refine(i);
        Choice g,l;
        f.query(i,need_local,g,l);
        if (i-ring < 2048) {
            Choice slow_g,slow_l;
            for (int j=0;j<i;++j) {
                U d=metric(p,f.points[j]);
                slow_g.add(d,j);
                if (need_local && f.inside[j]) slow_l.add(d,j);
            }
            if (slow_g.id!=g.id || slow_l.id!=l.id)
                throw std::runtime_error("nearest predecessor disagrees with exhaustive scan");
        }
        f.global_parent[i]=g.id;
        f.local_parent[i]=l.id;
        f.safe[i]=need_local && within_guard(centre,l.dist,r2);
        if (f.safe[i] && l.id!=g.id) throw std::runtime_error("certified edge disagreement");
        f.inside_count+=f.inside[i];
        f.insert(i);
    }
    // Return grid storage to the allocator before allocating the cut arrays.
    std::vector<int>().swap(f.next);
    std::vector<int>().swap(f.head);
    std::vector<int> global(n+ring),local(n+ring);
    std::vector<uint8_t> guarded(n+ring);
    std::vector<double> length(n+ring);
    for (int cut : {4,16,64,256,1024,4096,16384,65536}) {
        if (cut>=n) continue;
        int end=ring+cut;
        for (int i=0;i<end;++i) { global[i]=local[i]=i; guarded[i]=1; length[i]=0; }
        int core=0,unsafe=0,mismatch=0,violation=0,length_fail=0;
        double max_length=0;
        for (int i=end;i<n+ring;++i) {
            global[i]=global[f.global_parent[i]];
            if (!f.inside[i]) continue;
            int p=f.local_parent[i];
            local[i]=(p<0 ? -1 : local[p]);
            guarded[i]=(p>=0 && f.safe[i] && guarded[p]);
            length[i]=(p<0 ? std::numeric_limits<double>::infinity() :
                       length[p]+std::sqrt(double(metric(f.points[i],f.points[p])))/radius);
            if (4*metric(f.points[i],o)>=r2) continue;
            ++core;
            unsafe+=!guarded[i];
            mismatch+=local[i]!=global[i];
            violation+=guarded[i] && local[i]!=global[i];
            length_fail+=length[i]>=0.25;
            max_length=std::max(max_length,length[i]);
        }
        std::cout << seed << '\t' << layout << '\t' << n << '\t' << cut << '\t' << core
                  << '\t' << unsafe << '\t' << mismatch << '\t' << violation << '\t' << length_fail
                  << '\t' << max_length << std::endl;
        if (violation) return 3;
    }
}
