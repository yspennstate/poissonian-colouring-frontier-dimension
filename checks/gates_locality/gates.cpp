// Exact nearest-colour checks for a family of narrow two-gate templates.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

using I = int64_t;
using W = __int128_t;
struct Point { I x,y; int color; };
struct Counts { uint64_t queries=0, comparisons=0, wrong=0, ties=0; };

Counts trial(int m, int order, int jitter, bool deleteSecondRoute) {
    const I dx=I(m)*m-1, dy=2*m, norm=I(m)*m+1, L=256;
    const I outer=(6*L*norm+dy-1)/dy;
    const I r=100*outer*norm, supply=r/5;
    // The distinguished pair has separation r. Each endpoint's nearest old
    // opposite site is exactly 0.9r away, the limiting local-pair margin.
    std::vector<Point> old={{0,-r/2,0},{0,r/2,1},{0,-2*r/5,0},{0,2*r/5,1}};
    Counts result;
    std::mt19937_64 rng(260231+11*m+3*order+jitter);
    const I noise=jitter ? norm/64 : 0;
    auto offset=[&]() -> I { return noise ? I(rng()%(2*noise+1))-noise : 0; };
    auto plant=[&](I x,I y,int intended) {
        Point p{x+offset(),y+offset(),intended};
        const W infinity=W(1)<<120;
        W byColor[2]={infinity,infinity};
        for (const auto &q : old) {
            const W a=p.x-q.x, b=p.y-q.y;
            byColor[q.color]=std::min(byColor[q.color],a*a+b*b);
        }
        result.comparisons+=old.size();
        ++result.queries;
        result.ties+=byColor[0]==byColor[1];
        p.color=byColor[0]<=byColor[1] ? 0 : 1;
        result.wrong+=byColor[intended]>=byColor[1-intended];
        old.push_back(p);
    };
    plant(0,-supply,0);
    plant(0, supply,1);
    const int first=order%2, second=1-first;
    auto route=[&](int color) {
        const int s=color ? 1 : -1;
        if (!(deleteSecondRoute && color==second)) {
            const I X=outer*dx, Y=outer*dy;
            const I stride=Y/4;
            const I steps=(X+supply-Y+stride-1)/stride;
            for (I j=1; j<=steps; ++j)
                plant(I(W(X)*j/steps),s*(supply+I(W(Y-supply)*j/steps)),color);
            I t=outer;
            while (t>L+1) {
                // Stay short relative to the separation of the opposite rays.
                t-=std::min(t-L-1,std::max<I>(1,t*dy/(8*norm)));
                plant(t*dx,s*t*dy,color);
            }
        } else {
            plant((L+1)*dx,s*(L+1)*dy,color);
        }
    };
    auto child=[&](int color,I i) {
        plant((L-i)*dx,(color ? 1 : -1)*(L-i)*dy,color);
    };
    route(first);
    if (order<2) {
        for (int k=1; k<=3; ++k) child(first,k);
        route(second);
        for (int k=1; k<=3; ++k) child(second,k);
    } else {
        route(second);
        for (int k=1; k<=3; ++k) {
            child(first,k);
            child(second,k);
        }
    }
    return result;
}
int main() {
    std::cout << "m\torder\tjitter\tomit_second_route\tqueries\tcomparisons\twrong_or_tied\tcross_color_ties\n";
    for (int m : {2,4,8,16,32,64,128}) {
        for (int order=0; order<4; ++order) for (int jitter=0; jitter<=1; ++jitter) {
            for (bool omit : {false,true}) {
                const auto a=trial(m,order,jitter,omit);
                std::cout << m << '\t' << order << '\t' << jitter << '\t' << omit
                          << '\t' << a.queries << '\t' << a.comparisons << '\t' << a.wrong << '\t' << a.ties << '\n';
                if (omit!=bool(a.wrong)) throw std::runtime_error("unexpected gate outcome");
            }
        }
    }
}
