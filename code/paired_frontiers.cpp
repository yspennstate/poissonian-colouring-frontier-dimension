// Finite-grid, paired-prefix experiment for planar Poissonian colouring.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

struct Point { double x, y; };

class SpatialIndex {
    const std::vector<Point>& points;
    std::vector<int> heads{ -1 };
    std::vector<int> next;
    int side = 1;
    int used = 0;

    int cell(double x) const { return std::min(side - 1, int(x * side)); }
    void put(int id) {
        int b = cell(points[id].x) + side * cell(points[id].y);
        next[id] = heads[b];
        heads[b] = id;
    }

public:
    explicit SpatialIndex(const std::vector<Point>& p): points(p), next(p.size(), -1) {}
    void append(int id) {
        if (id != used) throw std::runtime_error("nonconsecutive site ID");
        if (used >= 4*side*side) {
            side *= 2;
            heads.assign(side*side, -1);
            for (int i=0; i<used; ++i) put(i);
        }
        put(id);
        ++used;
    }
    int nearest(Point p) const {
        const int cx = cell(p.x), cy = cell(p.y);
        double best = std::numeric_limits<double>::infinity();
        int id = -1;
        auto visit = [&](int x, int y) {
            if (x<0 || x>=side || y<0 || y>=side) return;
            for (int i=heads[y*side+x]; i!=-1; i=next[i]) {
                double dx = points[i].x-p.x, dy = points[i].y-p.y;
                double d = dx*dx+dy*dy;
                if (d<best || (d==best && i<id)) { best=d; id=i; }
            }
        };
        for (int r=0; ; ++r) {
            for (int x=cx-r; x<=cx+r; ++x) {
                visit(x,cy-r);
                if (r>0) visit(x,cy+r);
            }
            for (int y=cy-r+1; y<cy+r; ++y) {
                visit(cx-r,y);
                if (r>0) visit(cx+r,y);
            }
            double outside = std::numeric_limits<double>::infinity();
            if (cx-r>0) outside = std::min(outside, p.x-double(cx-r)/side);
            if (cx+r+1<side) outside = std::min(outside, double(cx+r+1)/side-p.x);
            if (cy-r>0) outside = std::min(outside, p.y-double(cy-r)/side);
            if (cy+r+1<side) outside = std::min(outside, double(cy+r+1)/side-p.y);
            if (best < outside*outside) return id;
        }
    }
};

int brute(Point p, const std::vector<Point>& sites, const std::vector<int>& candidates) {
    int best=-1;
    double distance=std::numeric_limits<double>::infinity();
    for (int i: candidates) {
        double dx = p.x-sites[i].x, dy = p.y-sites[i].y;
        double d=dx*dx+dy*dy;
        if (d<distance || (d==distance && i<best)) { best=i; distance=d; }
    }
    return best;
}

constexpr int cut = 16;
using Flags = std::array<int,3>;

void measure(int trial, int n, int grid, const SpatialIndex& index,
             const std::vector<int>& clan, const std::array<int,cut>& colour,
             const std::array<int,cut>& reordered) {
    std::vector<Flags> labels(grid*grid);
    for (int y=0; y<grid; ++y) for (int x=0; x<grid; ++x) {
        int site = index.nearest({(x+0.5)/grid,(y+0.5)/grid});
        int c = clan[site];
        labels[y*grid+x] = {colour[c],reordered[c],c};
    }
    for (int boxes: {16,32,64,128}) {
        int step=grid/boxes;
        Flags count{};
        for (int by=0; by<grid; by+=step) for (int bx=0; bx<grid; bx+=step) {
            Flags mixed{}, first=labels[by*grid+bx];
            for (int y=by; y<by+step; ++y) for (int x=bx; x<bx+step; ++x) {
                for (int j=0; j<3; ++j) mixed[j] |= labels[y*grid+x][j]!=first[j];
            }
            if (mixed[0]>mixed[2] || mixed[1]>mixed[2]) throw std::runtime_error("clan inclusion");
            for (int j=0; j<3; ++j) count[j]+=mixed[j];
        }
        std::cout<<trial<<','<<n<<','<<grid<<','<<boxes<<','<<count[0]<<','<<count[1]<<','<<count[2]<<'\n';
    }
    std::cout.flush();
}

int main(int argc, char** argv) {
    if (argc!=3) return 2;
    int first=std::atoi(argv[1]), trials=std::atoi(argv[2]);
    constexpr int max_n=1048576, grid=512;
    std::cout<<"trial,sites,pixel_grid,boxes_per_side,original,reversed,all_clans\n";
    for (int trial=first; trial<first+trials; ++trial) {
        std::mt19937_64 rng(238771ULL+trial);
        auto uniform = [&]() { return double(rng()>>11) * 0x1p-53; };
        std::vector<Point> sites(max_n);
        sites[0]={0.25,0.5}; sites[1]={0.75,0.5};
        for (int i=2; i<max_n; ++i) sites[i]={uniform(),uniform()};
        std::array<int,cut> colour{}, reordered{};
        auto prefix_colours = [&](bool reverse, std::array<int,cut>& out) {
            std::vector<int> seen{0,1};
            out[0]=0; out[1]=1;
            for (int j=2; j<cut; ++j) {
                int i=reverse ? cut+1-j : j;
                out[i]=out[brute(sites[i],sites,seen)];
                seen.push_back(i);
            }
        };
        prefix_colours(false,colour);
        prefix_colours(true,reordered);
        SpatialIndex index(sites);
        std::vector<int> clan(max_n);
        std::vector<int> validation;
        for (int i=0; i<max_n; ++i) {
            if (i>=2) {
                int parent=index.nearest(sites[i]);
                if (i<600 && parent!=brute(sites[i],sites,validation))
                    throw std::runtime_error("nearest-neighbour mismatch");
                clan[i] = i<cut ? i : clan[parent];
            } else clan[i]=i;
            if (i<600) validation.push_back(i);
            index.append(i);
            if (i+1==65536 || i+1==max_n) measure(trial,i+1,grid,index,clan,colour,reordered);
        }
    }
}
