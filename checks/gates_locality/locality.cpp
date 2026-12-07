// Finite audit of ancestry in the unit square and in a disk K, using shared rain.
// Distances used to choose parents are squared integers on a 2^30 by 2^30 grid.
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
#include <string>
#include <vector>

using U = uint32_t;
using Wide = uint64_t;
constexpr int SIDE = 1 << 30;
constexpr Wide INF = std::numeric_limits<Wide>::max();

struct Point { int x, y; U next, local; };
Wide sq(int x) { return Wide(int64_t(x)*x); }
Wide distance2(const Point &a, const Point &b) {
    return sq(a.x-b.x) + sq(a.y-b.y);
}

struct Best {
    U id = 0;
    Wide dist = INF;
    void offer(U i, Wide dist2) {
        if (dist2 < dist || (dist2 == dist && i < id)) {
            dist = dist2;
            id = i;
        }
    }
};

struct Grid {
    std::vector<Point> sites;
    std::vector<U> heads = {0};
    int shift = 30, width = 1;
    explicit Grid(U limit) {
        sites.reserve(size_t(limit)+3);
        sites.push_back({0,0,0,0}); // null index
    }
    void link(U i) {
        auto &p = sites[i];
        auto &head = heads[(p.y>>shift)*width + (p.x>>shift)];
        p.next = head;
        head = i;
    }
    void add(Point p) {
        if (sites.size()-1 == 16ULL*width*width) {
            width *= 2;
            --shift;
            heads.assign(size_t(width)*width, 0);
            for (U i=1; i<sites.size(); ++i) link(i);
        }
        sites.push_back(p);
        link(sites.size()-1);
    }
    Best nearest(const Point &p, bool localOnly) const {
        Best best;
        const int cx=p.x>>shift, cy=p.y>>shift;
        auto visit = [&](int x, int y) {
            for (U i=heads[y*width+x]; i; i=sites[i].next) {
                if (!localOnly || sites[i].local)
                    best.offer(i, distance2(p,sites[i]));
            }
        };
        for (int k=0; k<width; ++k) {
            const int loX=std::max(0,cx-k), hiX=std::min(width-1,cx+k);
            const int loY=std::max(0,cy-k), hiY=std::min(width-1,cy+k);
            if (cy-k>=0)
                for (int x=loX; x<=hiX; ++x) visit(x,cy-k);
            if (k && cy+k<width)
                for (int x=loX; x<=hiX; ++x) visit(x,cy+k);
            for (int y=std::max(loY,cy-k+1); y<=std::min(hiY,cy+k-1); ++y) {
                if (cx-k>=0) visit(cx-k,y);
                if (k && cx+k<width) visit(cx+k,y);
            }
            // Any unvisited cell is separated by at least this axis distance.
            int gap=SIDE;
            if (loX) gap=std::min(gap, p.x-(loX<<shift));
            if (hiX+1<width) gap=std::min(gap, ((hiX+1)<<shift)-p.x);
            if (loY) gap=std::min(gap, p.y-(loY<<shift));
            if (hiY+1<width) gap=std::min(gap, ((hiY+1)<<shift)-p.y);
            if (gap==SIDE || (best.id && best.dist<sq(gap))) break;
        }
        return best;
    }
    Best brute(const Point &p, bool localOnly) const {
        Best b;
        for (U j=1; j<sites.size(); ++j)
            if (!localOnly || sites[j].local) b.offer(j,distance2(p,sites[j]));
        return b;
    }
};

struct Node {
    U time, parent, unsafe, mismatch;
    double edge, longest;
};

int main(int argc, char **argv) {
    if (argc!=4) throw std::runtime_error("arguments: log2_N seed layout");
    const int power=std::stoi(argv[1]), layout=std::stoi(argv[3]);
    if (power<12 || power>25 || layout<0 || layout>3)
        throw std::runtime_error("power 12..25, layout 0..3");
    const U n=1U<<power;
    const Wide seed=std::stoull(argv[2]);
    std::mt19937_64 rng(seed);
    const int radius=(layout<2 ? SIDE/4 : SIDE/16);
    const int gap=SIDE/1024;
    const int center=((layout%2)==0 ? SIDE/2 : radius+gap);
    Point o{center,center,0,0};
    Grid grid(n);
    grid.add({0,0,0,0});
    grid.add({SIDE-1,SIDE-1,0,0});
    std::vector<Node> nodes;
    const double expected=acos(-1.0)*sq(radius)/sq(SIDE)*n;
    nodes.reserve(size_t(expected+16*sqrt(expected)+4096));
    nodes.push_back({0,0,0,0,0,-1});
    U core=0, lastUnsafe=0, lastMismatch=0, bruteChecks=0, mismatches=0;
    for (U t=1; t<=n; ++t) {
        Point p{int(rng()>>34),int(rng()>>34),0,0};
        const Wide radial=distance2(p,o);
        if (radial<sq(radius)) {
            const Best full=grid.nearest(p,false);
            Best local=full;
            if (!grid.sites[full.id].local)
                local=(nodes.size()==1 ? Best{} : grid.nearest(p,true));
            if (t<=4096 || (t==n && power<=16)) {
                if (full.id!=grid.brute(p,false).id || local.id!=grid.brute(p,true).id)
                    throw std::runtime_error("brute force disagrees with index");
                ++bruteChecks;
            }
            const U parent=grid.sites[local.id].local;
            const bool different=full.id!=local.id;
            const double length=local.id ? sqrt(double(local.dist))/SIDE : 0;
            // Certify edge < dist(p,K^c) by exact integer comparison of
            // sqrt(radial)+sqrt(local.dist) < radius.  Products fit in 128 bits.
            bool protectedEdge=false;
            if (local.id && radial+local.dist<sq(radius)) {
                const Wide h=sq(radius)-radial-local.dist;
                protectedEdge=(__uint128_t(h)*h > 4*__uint128_t(radial)*local.dist);
            }
            if (protectedEdge && different)
                throw std::runtime_error("an exterior point beat a protected parent");
            mismatches+=different;
            const bool inCore=radial<sq(radius/2);
            const U unsafe=protectedEdge ? nodes[parent].unsafe : t;
            const U mismatch=different ? t : nodes[parent].mismatch;
            if (inCore) {
                ++core;
                lastUnsafe=std::max(lastUnsafe,unsafe);
                lastMismatch=std::max(lastMismatch,mismatch);
            }
            if (nodes.size()==nodes.capacity())
                throw std::runtime_error("disk sample exceeds allocation");
            p.local=nodes.size();
            nodes.push_back({t,parent,unsafe,mismatch,length,inCore ? 0.0 : -1.0});
        }
        grid.add(p);
    }
    std::array<double,26> maxLength{};
    for (U i=nodes.size()-1; i>0; --i) {
        const auto &child=nodes[i];
        if (child.longest<0 || !child.parent) continue;
        auto &parent=nodes[child.parent];
        const double through=child.longest+child.edge;
        parent.longest=std::max(parent.longest,through);
        // This last edge crosses cuts in [parent.time, child.time).
        for (int k=31-__builtin_clz(child.time-1); (1U<<k)>=parent.time; --k) {
            maxLength[k]=std::max(maxLength[k],through);
            if (k==0) break;
        }
    }
    std::cout << "trial\t" << seed << '\t' << layout << '\t' << n << '\t'
              << nodes.size()-1 << '\t' << core << '\t' << mismatches << '\t'
              << lastUnsafe << '\t' << lastMismatch << '\t' << bruteChecks << '\n';
    for (int k=2; k<power; ++k) {
        if ((1U<<k)<nodes[1].time) continue; // no restricted root yet
        std::cout << "cut\t" << seed << '\t' << layout << '\t' << (1U<<k)
                  << '\t' << std::setprecision(12) << maxLength[k] << '\n';
    }
}
