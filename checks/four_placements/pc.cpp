// Independent simulation of Poisson colouring (d=2), BBCS ALEA 2023 model.
// usage: pc N seed rx ry bx by  -> prints log2 box counts of "bichromatic" boxes, k=1..K
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <cstdint>
using namespace std;
struct P{double x,y;int c;};
int main(int argc,char**argv){
  long N=atol(argv[1]); unsigned long sd=strtoul(argv[2],0,10);
  double rx=atof(argv[3]),ry=atof(argv[4]),bx=atof(argv[5]),by=atof(argv[6]);
  mt19937_64 g(sd); uniform_real_distribution<double> U(0,1);
  vector<P> pts; pts.reserve(N+2);
  pts.push_back({rx,ry,0}); pts.push_back({bx,by,1});
  int G=1; vector<vector<int>> cell(1); cell[0]={0,1};
  auto rebuild=[&](int ng){G=ng; cell.assign((size_t)G*G,{}); for(int i=0;i<(int)pts.size();i++){int cx=min(G-1,(int)(pts[i].x*G)),cy=min(G-1,(int)(pts[i].y*G)); cell[(size_t)cx*G+cy].push_back(i);} };
  for(long n=0;n<N;n++){
    long m=pts.size(); int want=1; while((long)want*want*4<m) want*=2; if(want>G) rebuild(want);
    double x=U(g),y=U(g); int cx=min(G-1,(int)(x*G)),cy=min(G-1,(int)(y*G));
    double best=1e9; int bi=-1;
    for(int r=0;;r++){
      if(bi>=0 && (r-1)/(double)G>best) break;
      if(r>G) break;
      for(int i=cx-r;i<=cx+r;i++) for(int j=cy-r;j<=cy+r;j++){
        if(max(abs(i-cx),abs(j-cy))!=r) continue;
        if(i<0||j<0||i>=G||j>=G) continue;
        for(int id:cell[(size_t)i*G+j]){double dx=pts[id].x-x,dy=pts[id].y-y,d=sqrt(dx*dx+dy*dy); if(d<best){best=d;bi=id;}}
      }
    }
    pts.push_back({x,y,pts[bi].c}); cell[(size_t)cx*G+cy].push_back(pts.size()-1);
  }
  int K=12;
  for(int k=1;k<=K;k++){
    int s=1<<k; vector<uint8_t> f((size_t)s*s,0);
    for(auto&p:pts){int i=min(s-1,(int)(p.x*s)),j=min(s-1,(int)(p.y*s)); f[(size_t)i*s+j]|=(1<<p.c);}
    long cnt=0; for(auto v:f) if(v==3) cnt++;
    printf("%d %ld\n",k,cnt);
  }
}
