// Study 35. Forward likelihoods for three hypotheses and smoothed sibling states.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

using State = std::array<double,3>;

static constexpr State prior{.25,.50,.25};

static State move_state(State p, double q) {
    const double r=1-q;
    return {p[0]*r*r + p[1]*r*q + p[2]*q*q,
            (p[0]+p[2])*2*q*r + p[1]*(r*r+q*q),
            p[0]*q*q + p[1]*r*q + p[2]*r*r};
}

extern "C" int greedy(int n, const double *cm, double gap, int *out) {
    int k=0;
    for (int i=0; i<n; ++i)
        if (!k || cm[i]-cm[out[k-1]]>=gap) out[k++]=i;
    return k;
}

// Include grid points in the sibling chain with a unit emission. The original
// two-state scanner advances between observed markers only. Output log L by
// chromosome, in the order parent-child, sibling, scanner, zero copies.
extern "C" int smooth(int n, const int *chr, const double *cm, const double *b,
                      const int8_t *obs, double error, double *ll, double *post) {
    std::vector<State> forward(n), emission(n);
    std::vector<double> q(n);
    const double flip=2*error*(1-error);
    double scanner=0, last=0;
    bool fresh=true;
    for (int i=0; i<n; ++i) {
        const bool start=i==0 || chr[i]!=chr[i-1];
        if (start) fresh=true;
        else q[i]=-.5*std::expm1(-.04*(cm[i]-cm[i-1]));
        State p=start ? prior : move_state(forward[i-1], q[i]);
        State &e=emission[i];
        if (obs[i]<0) {
            e={1,1,1};
            forward[i]=p;
            continue;
        }
        double *l=ll+4*(chr[i]-1);
        for (int k=0; k<=2; ++k) {
            double diff=flip+(1-2*flip)*b[i]*(1-.25*k);
            e[k]=obs[i] ? diff : 1-diff;
            p[k]*=e[k];
        }
        double total=p[0]+p[1]+p[2];
        for (int k=0; k<=2; ++k) forward[i][k]=p[k]/total;
        l[0]+=std::log(e[1]);
        l[1]+=std::log(total);
        l[3]+=std::log(e[0]);
        if (fresh) scanner=.04;
        else {
            const double d=std::clamp((cm[i]-last)*.01,1e-6,.5);
            scanner=(1-scanner)*(-std::expm1(-.35*d))+scanner*std::exp(-3.5*d);
        }
        const double z=(1-scanner)*e[0]+scanner*e[1];
        scanner=scanner*e[1]/z;
        l[2]+=std::log(z);
        last=cm[i];
        fresh=false;
    }

    // Reversibility allows a second forward filter in reverse order.
    // It includes only sites strictly to the right of the target point.
    State right=prior;
    for (int i=n-1; i>=0; --i) {
        if (i==n-1 || chr[i]!=chr[i+1]) right=prior;
        double total=0, norm=0;
        for (int k=0; k<=2; ++k) {
            post[3*i+k]=forward[i][k]*right[k]/prior[k];
            total+=post[3*i+k];
            right[k]*=emission[i][k];
            norm+=right[k];
        }
        if (!(total>0 && norm>0)) return 1;
        for (int k=0; k<=2; ++k) {
            post[3*i+k]/=total;
            right[k]/=norm;
        }
        right=move_state(right,q[i]);
    }
    return 0;
}
