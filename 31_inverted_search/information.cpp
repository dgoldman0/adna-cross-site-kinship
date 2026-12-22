// Design-only prediction. The ranked people contribute call masks, not flanking alleles.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
using U=uint8_t;
extern "C" void forecast(int n,int sites,int jobs,int workers,const int *members,
    const double *years,const int *span,const double *cm,const U *calls,
    const int *groups,const int *peers,double *out){
    #pragma omp parallel num_threads(workers)
    {
        std::vector<int> seen(n,-1);
        std::vector<U> z,o;
        #pragma omp for schedule(dynamic,64)
        for(int j=0;j<jobs;++j){
            const int *a=members+5*j;
            int k=0;
            while(k<4 && a[k]>=0) ++k;
            const int *edges=span+6*a[4];
            int c=edges[0];
            double low=edges[1], first=1e12;
            for(int m=0;m<k;++m) first=std::min(first,years[a[m]]);
            int bank[160], count=0;
            for(int m=0;m<k;++m) for(int r=0;r<40;++r){
                int b=peers[(c*n+a[m])*40+r];
                if (b<0 || seen[b]==j) continue;
                seen[b]=j;
                bool valid=true;
                for(int i=0;i<k;++i) if(groups[a[i]]==groups[b]) valid=false;
                if(valid) bank[count++]=b;
            }
            if(count<20) continue;
            double side[2]={0,0};
            for(int right=0;right<2;++right) {
                int start=edges[2+right*2], len=edges[3+right*2]-start;
                z.assign(len,0);o.assign(len,0);
                for(int q=0;q<count;++q) {
                    const U *r=calls+size_t(bank[q])*sites+start;
                    #pragma omp simd
                    for(int l=0;l<len;++l) {
                        z[l]+=r[l]==0;
                        o[l]+=r[l]==1;
                    }
                }
                double last=-1;
                int used=0;
                double largest=0;
                for(int step=0;step<len;++step) {
                    int l=right?step:len-1-step;
                    if(z[l]<2 || o[l]<2 || z[l]+o[l]<14) continue;
                    double d=right?(cm[start+l]-low-8):(low-cm[start+l]);
                    if(d-last<.02-1e-9) continue;
                    int avail=0, live[4];
                    for(int i=0;i<k;++i)
                        if(calls[size_t(a[i])*sites+start+l]<2) live[avail++]=a[i];
                    if(avail<2) continue;
                    largest=std::max(largest,d-std::max(last,0.));
                    last=d;
                    ++used;
                    double w=std::exp(-.12*d)-std::exp(-.48*d);
                    for(int i=0;i<avail;++i) for(int b=i+1;b<avail;++b){
                        double r=(years[live[i]]+years[live[b]]-2*first)/28.;
                        side[right]+=w*w*std::exp(-.02*r*d);
                    }
                }
                out[j*5+1+right]=used;
                out[j*5+3+right]=std::max(largest,24-std::max(0.,last));
            }
            if(side[0]+side[1]>0) out[j*5]=4.*side[0]*side[1]/(k*(side[0]+side[1]));
        }
    }
}
