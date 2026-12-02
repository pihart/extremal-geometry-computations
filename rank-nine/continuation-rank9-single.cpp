// Feed the output of continuation-rank9-scan to this program.
// Arguments: proposed rational bound numerator denominator, e.g. 46 25.
// Only unresolved rows are written to stdout; exact single-vector decisions use GMP.
#include <gmpxx.h>
#include <array>
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <stdexcept>
#include <algorithm>

static_assert(sizeof(long) >= 8, "64-bit long required for integer Gram updates");
constexpr int n = 9;
using Vec = std::array<long,n>;
using Gram = std::array<Vec,n>;
using Real = std::array<std::array<double,n>,n>;

mpz_class determinant(const Gram& g) {
    std::array<std::array<mpz_class,n>,n> a;
    for (int i=0;i<n;i++) for (int j=i;j<n;j++) a[i][j] = g[i][j];
    mpz_class last=1, tmp;
    for (int k=0;k<n-1;k++) {
        if (a[k][k]<=0) throw std::runtime_error("invalid principal minor");
        for (int i=k+1;i<n;i++) for (int j=i;j<n;j++) {
            tmp=a[i][j]*a[k][k]-a[k][i]*a[k][j];
            mpz_divexact(a[i][j].get_mpz_t(),tmp.get_mpz_t(),last.get_mpz_t());
        }
        last=a[k][k];
    }
    if(a[n-1][n-1]<=0) throw std::runtime_error("invalid Gram determinant");
    return a[n-1][n-1];
}

struct ShortVector {
    Real lower{};
    Vec z{}, best{};
    std::array<double,n> y{};
    double best_norm;

    ShortVector(const Gram& gram,double limit): best_norm(limit) {
        for(int i=0;i<n;i++) for(int j=0;j<=i;j++) {
            double entry=gram[i][j];
            for(int k=0;k<j;k++) entry-=lower[i][k]*lower[j][k];
            lower[i][j]=(i==j ? std::sqrt(entry):entry/lower[j][j]);
            if (!std::isfinite(lower[i][j]) || (i==j && lower[i][j]<=0)) return; // no candidate, never a rejection
        }
        visit(0,0.0,false);
    }
    void visit(int i,double partial,bool nonzero) {
        if(i==n) {
            if(nonzero && partial<best_norm) {best_norm=partial;best=z;}
            return;
        }
        double center=0;
        for(int j=0;j<i;j++) center+=lower[i][j]*y[j];
        double half=lower[i][i]*std::sqrt(std::max(0.0,best_norm-partial));
        if (!std::isfinite(center) || !std::isfinite(half) ||
            std::abs(center)+half>1000000) return; // candidate-generation limit only
        long low=std::ceil(center-half),high=std::floor(center+half);
        // Until the first nonzero entry choose a nonnegative coordinate, using symmetry.
        if(!nonzero) low=std::max(0L,low);
        for(long val=low;val<=high;val++) {
            z[i]=val; y[i]=(val-center)/lower[i][i];
            double next=partial+y[i]*y[i];
            if(next<best_norm) visit(i+1,next,nonzero || val!=0);
        }
    }
};

mpq_class power(mpq_class x, unsigned exponent) {
    mpz_class a,b;
    mpz_pow_ui(a.get_mpz_t(),x.get_num_mpz_t(),exponent);
    mpz_pow_ui(b.get_mpz_t(),x.get_den_mpz_t(),exponent);
    return mpq_class(a,b);
}

int main(int argc,char**argv) {
    if(argc!=3) return 1;
    mpq_class g(std::stol(argv[1]),std::stol(argv[2]));
    g.canonicalize();
    if(g<=0) return 1;
    const mpq_class v=g*g/4,T=power(4/g,9);
    std::string line;
    long rows=0, inside=0, special=0, passed=0, failed=0;
    while(std::getline(std::cin,line)) {
        std::istringstream in(line); std::string key; long scale;
        if(!(in>>key>>scale)) throw std::runtime_error("missing row");
        Gram a{}; long m=32768;
        for(int i=0;i<n;i++) {
            for(int j=i;j<n;j++) {
                if(!(in>>a[i][j])) throw std::runtime_error("incomplete Gram");
                a[j][i]=a[i][j];
            }
            m=std::min(m,a[i][i]);
        }
        if(m<=0) throw std::runtime_error("invalid diagonal");
        ++rows;
        auto det=determinant(a);
        mpq_class normalized(4,m); normalized.canonicalize();
        const mpq_class d=power(normalized,9)*det;
        if(d>=T) continue;
        ++inside;
        if(key=="0017:001746552"||key=="0019:030884313"||key=="0030:030301719") {
            ++special; continue;
        }
        ShortVector finder(a,4*v.get_d()/m+1e-9);
        const auto& z=finder.best;
        if(std::any_of(z.begin(),z.end(),[](long x){return x!=0;})) {
            // q=(m/4) zᵀG⁻¹z. Every acceptance checks the integer vector exactly.
            Gram mod=a;
            for(int i=0;i<n;i++) for(int j=i;j<n;j++) {
                if(std::abs(z[i])>1000000 || std::abs(z[j])>1000000)
                    throw std::runtime_error("vector exceeds safe update bounds");
                mod[i][j]+=z[i]*z[j]; mod[j][i]=mod[i][j];
            }
            mpq_class q=m*(determinant(mod)-det)/(mpq_class(4)*det);
            if(q<=0) throw std::runtime_error("invalid dual norm");
            if(q<v && (9*q<=v || d*(q/v)*power(8*q/(9*q-v),8)>=T)) {
                ++passed; continue;
            }
        }
        ++failed; std::cout<<line<<'\n';
    }
    std::cerr<<"forwarded="<<rows<<" inside="<<inside<<" external="<<special
             <<" single-vector="<<passed<<" unresolved="<<failed<<'\n';
    return (!std::cin.eof() || !std::cout.good() || special!=3) ? 1 : 0;
}
