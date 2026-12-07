// Brute-force check of every reported statistic on small samples.
// No spatial index, reverse path accumulation, or propagated failure times.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
struct Site {
    int64_t x,y;
    bool inside=false, unsafe=false, changed=false;
    int parent=0;
    double length=0;
};
int64_t dist2(const Site &a, const Site &b) {
    return (a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y);
}
int main(int argc, char **argv) {
    if (argc!=4) return 1;
    const int power=std::stoi(argv[1]), seed=std::stoi(argv[2]), layout=std::stoi(argv[3]);
    if (power<12 || power>15 || layout<0 || layout>3) return 2;
    const int64_t side=1LL<<30, r=side/(layout<2 ? 4 : 16);
    const int64_t center=layout%2 ? r+side/1024 : side/2;
    const Site o{center,center};
    std::mt19937_64 rng(seed);
    std::vector<Site> sites={{0,0},{0,0},{side-1,side-1}};
    std::array<double,26> lengths{};
    int first=0, local=0, core=0, diffs=0, lastBad=0, lastDiff=0, checked=0;
    for (int time=1; time<=(1<<power); ++time) {
        Site p{int64_t(rng()>>34),int64_t(rng()>>34)};
        const int64_t radial=dist2(p,o);
        p.inside=radial<r*r;
        if (p.inside) {
            int full=0, restricted=0;
            int64_t best=INT64_MAX, inner=INT64_MAX;
            for (size_t j=1; j<sites.size(); ++j) {
                const int64_t d=dist2(p,sites[j]);
                if (d<best) { best=d; full=j; }
                if (sites[j].inside && d<inner) { inner=d; restricted=j; }
            }
            p.parent=restricted;
            p.changed=full!=restricted;
            p.unsafe=!restricted || sqrtl(radial)+sqrtl(inner)>=r;
            if (restricted) p.length=sqrt(double(inner))/side;
            if (!first) first=time;
            ++local;
            diffs+=p.changed;
            checked+=time<=4096 || time==(1<<power);
        }
        sites.push_back(p);
        if (radial>=r*r/4) continue;
        ++core;
        for (int j=time+2; j; j=sites[j].parent) {
            if (sites[j].unsafe) lastBad=std::max(lastBad,j-2);
            if (sites[j].changed) lastDiff=std::max(lastDiff,j-2);
        }
        for (int k=2; k<power; ++k) {
            if ((1<<k)<first || (1<<k)>=time) continue;
            double length=0;
            for (int j=time+2; j-2>(1<<k); j=sites[j].parent)
                length+=sites[j].length;
            lengths[k]=std::max(lengths[k],length);
        }
    }
    std::cout<<"trial\t"<<seed<<'\t'<<layout<<'\t'<<(1<<power)<<'\t'<<local<<'\t'
             <<core<<'\t'<<diffs<<'\t'<<lastBad<<'\t'<<lastDiff<<'\t'<<checked<<'\n';
    for (int k=2; k<power; ++k)
        if ((1<<k)>=first)
            std::cout<<"cut\t"<<seed<<'\t'<<layout<<'\t'<<(1<<k)<<'\t'
                     <<std::setprecision(12)<<lengths[k]<<'\n';
}
