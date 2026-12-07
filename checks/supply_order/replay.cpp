// Brute-force nearest-predecessor colour replay. Input (binary, stdin): int32 d, int32 n0, int32 n;
// then n0 initial points (d doubles + int8 colour 0/1), then n planned points (d doubles + int8 wanted colour,
// -1 = don't care). Output: number of wrong decisions, index of first wrong, its nearest distance and the nearest
// right-colour distance.
#include <cstdio>
#include <vector>
#include <cmath>
#include <cstdint>
int main(){
  int32_t d,n0,n; if(fread(&d,4,1,stdin)!=1||fread(&n0,4,1,stdin)!=1||fread(&n,4,1,stdin)!=1) return 1;
  std::vector<double> P((size_t)(n0+n)*d); std::vector<int8_t> C(n0+n), W(n);
  for(int i=0;i<n0;i++){ if(fread(&P[(size_t)i*d],8,d,stdin)!=(size_t)d) return 1; if(fread(&C[i],1,1,stdin)!=1) return 1; }
  for(int i=0;i<n;i++){ if(fread(&P[(size_t)(n0+i)*d],8,d,stdin)!=(size_t)d) return 1; if(fread(&W[i],1,1,stdin)!=1) return 1; }
  long wrong=0, first=-1; double fd=0, fr=0;
  for(int i=0;i<n;i++){
    const double* p=&P[(size_t)(n0+i)*d]; int cur=n0+i; double best=1e300, bestr=1e300; int bk=-1;
    for(int k=0;k<cur;k++){ const double* q=&P[(size_t)k*d]; double s=0; for(int t=0;t<d;t++){double u=q[t]-p[t]; s+=u*u;}
      if(s<best){best=s;bk=k;} if(W[i]>=0 && C[k]==W[i] && s<bestr) bestr=s; }
    C[cur]=C[bk];
    if(W[i]>=0 && C[cur]!=W[i]){ if(first<0){first=i; fd=std::sqrt(best); fr=std::sqrt(bestr);} wrong++; }
  }
  printf("%ld %ld %.10g %.10g\n", wrong, first, fd, fr);
}
