// Stream short competitors for the charge-19 cyclic construction.
// Inputs are two columns of a rounded integer metric. The output filter
// includes the rounding error of the whole quadratic form.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>

namespace {
constexpr int n = 19, cap = 24;
constexpr long long scale = 10000000;
using Vec = std::array<int,n>;
const Vec graph = {1,1,0,0,1,2,2,3,1,3,1,0,3,2,1,0,2,2,2};
Vec col, small, lift, center, image;
std::array<long long,n> diag, cross;
bool reverse_sides;
long long representatives = 0, candidates = 0;

void score() {
    const Vec &x = reverse_sides ? lift : small;
    const Vec &y = reverse_sides ? small : lift;
    long long energy = 0;
    for (int i=0; i<n; ++i) {
        if (!x[i] && !y[i]) continue;
        for (int j=0; j<n; ++j) {
            int k = (n+i-j)%n;
            energy += diag[k]*(x[i]*x[j]+y[i]*y[j]) + 2*cross[k]*x[i]*y[j];
        }
    }
    ++representatives;
    if (energy > 8*scale*185/100 + 2*n*cap) return;
    ++candidates;
    for (int t : x) std::printf("%d ", t);
    for (int t : y) std::printf("%d ", t);
    std::puts("");
}

void lifts(int i, int nx, int ny, int remaining) {
    if (i==n) {
        if (nx+ny && (reverse_sides ? nx<ny : nx<=ny)) score();
        return;
    }
    for (int t=center[i]-4; t<=center[i]+4; t+=4) {
        int extra = t*t-center[i]*center[i];
        if (extra>remaining) continue;
        lift[i]=t;
        lifts(i+1,nx,ny+extra,remaining-extra);
    }
}

void complete(int nx) {
    // For a nonzero smaller half, take the largest of all signed cyclic shifts.
    // All ties represent the same smaller half and retaining them is harmless.
    for (int k=0;k<n;++k) for (int sign : {-1,1}) {
        for (int j=0;j<n;++j) {
            int t=sign*small[(j+k)%n];
            if (t>small[j]) return;
            if (t<small[j]) break;
        }
    }
    int ny=0;
    for (int j=0;j<n;++j) {
        center[j]=(image[j]%4+5)%4-1;
        ny+=center[j]*center[j];
    }
    if (nx+ny<=cap) lifts(0,nx,ny,cap-nx-ny);
}

void visit(int i, int nx) {
    if (i==n) { complete(nx); return; }
    int bound = i==0 ? 3 : small[0];
    for (int t=i==0 ? 0 : -bound;t<=bound;++t) {
        if (nx+t*t>cap/2) continue;
        small[i]=t;
        if (t) for (int k=0;k<n;++k) image[(k+i)%n]+=col[k]*t;
        visit(i+1,nx+t*t);
        if (t) for (int k=0;k<n;++k) image[(k+i)%n]-=col[k]*t;
    }
}
} // namespace

int main() {
    for (auto ptr : {&diag,&cross}) for (auto &v : *ptr)
        if (std::scanf("%lld",&v)!=1 || std::abs(v)>20000000) return 1;
    for (int side=0;side<2;++side) {
        reverse_sides=side;
        for (int j=0;j<n;++j) col[j]=graph[side ? (n-j)%n : j];
        visit(0,0);
    }
    std::fprintf(stderr,"%lld representatives, %lld near-threshold candidates\n",
                 representatives,candidates);
}
