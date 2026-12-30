// C-alpha beads. Distances in nm, unit mass and thermal energy.
// Only A enters the force. No proposal restraint acts during propagation.
#include <algorithm>
#include <cmath>
#include <vector>

struct Edge {
    int i, j;
    double length, k;
};
static double square(const double* a, const double* b) {
    double sum = 0;
    for (int d=0; d<3; ++d) sum += (a[d]-b[d])*(a[d]-b[d]);
    return sum;
}
struct Network {
    int n;
    std::vector<Edge> edges, neighbors;
    std::vector<double> last;

    Network(int n, const double* a) : n(n) {
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            double r=std::sqrt(square(a+3*i,a+3*j));
            double k = j-i==1 ? 40000 : j-i==2 ? 5500 : j-i==3 ? 1400 : -650;
            if (j-i<=3 || r<0.90) edges.push_back({i,j,r,k});
        }
    }
    void update(const double* x) {
        // 0.36 repulsive core + 0.16 skin. Rebuild before either partner
        // can close more than half the skin.
        if (!last.empty()) {
            int i=0;
            while (i<n && square(x+3*i,last.data()+3*i)<0.08*0.08) ++i;
            if (i==n) return;
        }
        last.assign(x,x+3*n);
        neighbors.clear();
        for (int i=0; i<n; ++i) for (int j=i+3; j<n; ++j)
            if (square(x+3*i,x+3*j)<0.52*0.52)
                neighbors.push_back({i,j,0.36,12000});
    }
    double force(const double* x, double* f) {
        update(x);
        std::fill_n(f,3*n,0.);
        double energy=0.;
        for (const auto* group: {&edges,&neighbors}) for (auto e: *group) {
            const int a=3*e.i, b=3*e.j;
            double r=std::sqrt(square(x+a,x+b)), q=r-e.length;
            if (group==&neighbors && q>=0) continue;
            double radial=e.k*q;
            if (e.k<0) {
                // U = k*w^2*(1-exp(-q^2/(2*w^2))), k = 650.
                const double w=0.05, g=std::exp(-q*q/(2*w*w));
                energy+=-e.k*w*w*(1-g);
                radial*=-g;
            } else {
                energy+=0.5*radial*q;
            }
            for (int d=0; d<3; ++d) {
                const double delta=radial*(x[a+d]-x[b+d])/std::max(r,1e-12);
                f[a+d]-=delta; f[b+d]+=delta;
            }
        }
        return energy;
    }
};

extern "C" double potential(int n, const double* a, const double* x, double* f) {
    return Network(n,a).force(x,f);
}
// BAOAB splitting. Fresh noise from the caller. Children can inherit the
// exact position and full-step velocity of their parent.
extern "C" void advance(int n, const double* a, double* x, double* v, const double* noise,
                        int count, int stride, double* out) {
    Network model(n,a);
    const double h=0.001, decay=std::exp(-10*2*h), scale=std::sqrt(1-decay*decay);
    std::vector<double> f(n*3);
    model.force(x,f.data());
    for (int t=1; t<=count; ++t) {
        for (int i=0; i<3*n; ++i) {
            v[i]+=h*f[i];
            x[i]+=h*v[i];
            v[i]=v[i]*decay+scale*(*noise++);
            x[i]+=h*v[i];
        }
        model.force(x,f.data());
        for (int i=0; i<3*n; ++i) v[i]+=h*f[i];
        if (t%stride==0) {
            std::copy_n(x,n*3,out);
            out+=n*3;
        }
    }
}
