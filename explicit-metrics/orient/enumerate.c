// Read integral numerator/denominator matrices for nested dual projections.
// Enumerate covector coordinates of all nonzero dual vectors in the given ball.
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef int64_t Z;
#define N 24
int n, radius_num, radius_den, box;
Z den[N], adj[N][N][N];
int x[N];
void visit(int k) {
  Z a=adj[k][k][k], b=0, c=0;
  for(int i=0;i<k;i++) {
    b+=adj[k][k][i]*x[i];
    for(int j=0;j<k;j++) c+=adj[k][i][j]*x[i]*x[j];
  }
  for(int u=-box;u<=box;u++) {
    Z q=a*u*u+2*b*u+c;
    if(radius_den*q>radius_num*den[k]) continue;
    x[k]=u;
    if(k+1<n) visit(k+1);
    else if(q>0) {
      for(int j=0;j<n;j++) printf("%d ",x[j]);
      puts("");
    }
  }
}
int main() {
  if(scanf("%d%d%d%d",&n,&radius_num,&radius_den,&box)!=4) return 1;
  assert(n<N && box<=8 && radius_num<=1000 && radius_den<=1000);
  for(int k=0;k<n;k++) {
    long long t;
    if(scanf("%lld",&t)!=1) return 1;
    den[k]=t;
    assert(den[k]>0 && den[k]<1000000000);
    for(int i=0;i<=k;i++) for(int j=0;j<=k;j++) {
      if(scanf("%lld",&t)!=1) return 1;
      assert(llabs(t)<1000000000);
      adj[k][i][j]=t;
    }
  }
  visit(0);
}
