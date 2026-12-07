// Finite-horizon cut ancestors for a square and the rain in an inner disk.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

using U32 = uint32_t;
using U64 = uint64_t;
using S64 = int64_t;
using Wide = __uint128_t;
constexpr U32 width = 1u << 30;
constexpr U32 radius = 3 * (width / 8);
constexpr U32 unsafe = 1u << 31;
constexpr U32 none = unsafe - 1;
constexpr U64 square(S64 x) { return U64(x*x); }

struct Point { U32 x, y; };
struct Node {
    Point p;
    U32 full = none, disk = none; // high bit on disk records an unprotected incoming edge
};
U64 dist(Point a, Point b) {
    return square(S64(a.x) - b.x) + square(S64(a.y) - b.y);
}
U64 radial(Point a) { return dist(a, {width/2, width/2}); }
bool protected_edge(U64 a, U64 b) {
    // sqrt(a) + sqrt(b) < radius; all comparisons exact, including near equality.
    const U64 rr = square(radius);
    if (a + b >= rr) return false;
    const U64 gap = rr - a - b;
    return Wide(gap)*gap > 4*Wide(a)*b;
}

struct Hit {
    U32 id = none;
    U64 d2 = std::numeric_limits<U64>::max();
    void see(U32 i, U64 d) {
        if (d < d2 || (d == d2 && i < id)) { id = i; d2 = d; }
    }
};
struct Pair { Hit full, disk; };

class Grid {
    const std::vector<Node>& nodes;
    std::vector<U32> next, head{none};
    int side = 1, shift = 30;
public:
    Grid(const std::vector<Node>& v, U32 n) : nodes(v), next(n) {}
    void add(U32 i) {
        const Point p = nodes[i].p;
        U32& bucket = head[(p.y >> shift) * side + (p.x >> shift)];
        next[i] = bucket;
        bucket = i;
    }
    void prepare(U32 i) {
        if (U64(i) < 4ull * side * side) return;
        side *= 2; --shift;
        head.assign(size_t(side) * side, none);
        for (U32 j = 0; j < i; ++j) add(j);
    }
    Pair nearest(Point q, bool need_disk) const {
        Pair result;
        const int cx = q.x >> shift, cy = q.y >> shift;
        const S64 cell = S64(1) << shift;
        auto visit = [&](int x, int y) {
            if (x < 0 || y < 0 || x >= side || y >= side) return;
            const S64 dx = std::max({x*cell - q.x, S64(q.x) - ((x+1)*cell-1), S64(0)});
            const S64 dy = std::max({y*cell - q.y, S64(q.y) - ((y+1)*cell-1), S64(0)});
            const U64 bound = need_disk ? result.disk.d2 : result.full.d2;
            if (square(dx) + square(dy) > bound) return;
            for (U32 j = head[y*side+x]; j != none; j = next[j]) {
                const U64 d = dist(q, nodes[j].p);
                result.full.see(j,d);
                if (need_disk && nodes[j].disk != none) result.disk.see(j,d);
            }
        };
        for (int ring=0; ; ++ring) {
            if (ring == 0) visit(cx,cy);
            else {
                for (int x=cx-ring; x<=cx+ring; ++x) {
                    visit(x,cy-ring); visit(x,cy+ring);
                }
                for (int y=cy-ring+1; y<cy+ring; ++y) {
                    visit(cx-ring,y); visit(cx+ring,y);
                }
            }
            const int left=cx-ring, right=cx+ring, top=cy-ring, bottom=cy+ring;
            S64 unseen = width*2ll;
            if (left>0) unseen=std::min(unseen,S64(q.x)-left*cell+1);
            if (right+1<side) unseen=std::min(unseen,(right+1)*cell-q.x);
            if (top>0) unseen=std::min(unseen,S64(q.y)-top*cell+1);
            if (bottom+1<side) unseen=std::min(unseen,(bottom+1)*cell-q.y);
            if (unseen == width*2ll || square(unseen) > (need_disk ? result.disk.d2 : result.full.d2))
                return result;
        }
    }
};

void build(std::vector<Node>& nodes, U64 seed) {
    std::mt19937_64 random(seed);
    Grid grid(nodes, nodes.size());
    nodes[0] = {{width/32, width/2},0,none};
    nodes[1] = {{width-width/32, width/2},1,none};
    grid.add(0); grid.add(1);
    U64 inside_count=0, protected_count=0, parent_differences=0;
    for (U32 i=2; i<nodes.size(); ++i) {
        grid.prepare(i);
        Node& n = nodes[i];
        n.p = {U32(random() >> 34), U32(random() >> 34)};
        const U64 r2 = radial(n.p);
        const bool inside = r2 < square(radius);
        const bool need_disk = inside && inside_count>0;
        Pair hits = grid.nearest(n.p,need_disk);
        if (i<1024 || i%262147==0) {
            Pair slow;
            for (U32 j=0; j<i; ++j) {
                const U64 d = dist(n.p,nodes[j].p);
                slow.full.see(j,d);
                if (need_disk && nodes[j].disk!=none) slow.disk.see(j,d);
            }
            if (hits.full.id!=slow.full.id || hits.disk.id!=slow.disk.id)
                throw std::logic_error("grid disagrees with full scan");
        }
        n.full = hits.full.id;
        if (inside) {
            ++inside_count;
            if (!need_disk) n.disk = i | unsafe;
            else {
                const bool safe = protected_edge(r2,hits.disk.d2);
                n.disk = hits.disk.id | (safe ? 0 : unsafe);
                protected_count += safe;
                const bool differs = hits.full.id != hits.disk.id;
                parent_differences += differs;
                if (safe && differs) throw std::logic_error("protected edge differs");
            }
        }
        grid.add(i);
        if ((i & (i+1))==0 && i>100000)
            std::cout<<"build "<<seed<<" "<<i+1<<" "<<inside_count<<" "<<protected_count
                     <<" "<<parent_differences<<std::endl;
    }
}

void blocks(const std::vector<Node>& nodes, U64 seed) {
    for (U32 start=4; start<nodes.size(); start*=2) {
        std::vector<double> length(start);
        std::vector<U32> depth(start);
        U32 max_depth=0;
        double max_edge=0, max_length=0;
        for (U32 i=start; i<2*start; ++i) {
            if (nodes[i].disk==none) continue;
            const U32 parent=nodes[i].disk & ~unsafe;
            if (parent==i) continue;
            const double edge=std::sqrt(double(dist(nodes[i].p,nodes[parent].p)))/width;
            const double path=edge + (parent<start ? 0 : length[parent-start]);
            const U32 hops=1 + (parent<start ? 0 : depth[parent-start]);
            length[i-start]=path; depth[i-start]=hops;
            max_edge=std::max(max_edge,edge);
            max_depth=std::max(max_depth,hops);
            max_length=std::max(max_length,path);
        }
        std::cout<<"block "<<seed<<" "<<start<<" "<<max_edge<<" "<<max_depth<<" "<<max_length<<std::endl;
    }
}

struct Roots { U32 full, disk; };
struct Counts { U64 tested=0, protected_paths=0, differing=0; };

void cuts(const std::vector<Node>& nodes, U64 seed) {
    std::vector<Roots> roots(nodes.size());
    // Separate area categories expose the lack of a uniform certificate at the disk boundary.
    for (U32 cut=4; cut<nodes.size(); cut*=4) {
        for (U32 i=0; i<cut; ++i) roots[i]={i, nodes[i].disk==none ? none : i};
        std::array<Counts,3> bands{};
        for (U32 i=cut; i<nodes.size(); ++i) {
            roots[i].full=roots[nodes[i].full].full;
            if (nodes[i].disk==none) continue;
            const U32 parent=nodes[i].disk & ~unsafe;
            U32 local = parent==i ? none | unsafe : roots[parent].disk;
            roots[i].disk = local | (nodes[i].disk & unsafe);
            const bool safe = !(roots[i].disk & unsafe);
            const bool mismatch=(roots[i].disk & ~unsafe) != roots[i].full;
            if (safe && mismatch) throw std::logic_error("protected cut ancestor differs");
            const U64 r2=radial(nodes[i].p);
            int band = r2 <= square(radius/2) ? 0 : (r2 <= square(15*(radius/16)) ? 1 : 2);
            auto& stats=bands[band];
            ++stats.tested; stats.protected_paths+=safe; stats.differing+=mismatch;
        }
        for (size_t b=0; b<bands.size(); ++b) {
            const auto& s=bands[b];
            std::cout<<"cut "<<seed<<" "<<cut<<" "<<b<<" "<<s.tested<<" "<<s.protected_paths
                     <<" "<<s.differing<<std::endl;
        }
    }
}
int main(int argc, char** argv) {
    if (argc!=3) return 2;
    const int power=std::stoi(argv[1]);
    if (power<10 || power>25) throw std::invalid_argument("size exponent outside 10..25");
    const U64 seed=std::stoull(argv[2]);
    std::cout<<std::setprecision(12);
    std::vector<Node> nodes(1u<<power);
    build(nodes,seed);
    blocks(nodes,seed);
    cuts(nodes,seed);
    std::cout<<"done "<<seed<<" "<<nodes.size()<<std::endl;
}
