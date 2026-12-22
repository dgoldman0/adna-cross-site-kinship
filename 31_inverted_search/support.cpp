// Re-check each nominated position with the union of the endpoints' reference banks.
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <vector>
using Byte=uint8_t;

extern "C" void local(int size,int n,int sites,int workers,const int* jobs,const int* bounds,
    const int* peers,const int* group,const Byte* genome,const Byte* transversion,double* results) {
    double term[81][81]={};
    for (int k=14;k<=80;k++) for (int b=2;b<=k-2;b++)
        term[k][b]=std::log(.75+.25*(k+1)/(b+.5));
    const double penalty=std::log(.75);
    #pragma omp parallel num_threads(workers)
    {
        std::vector<int> seen(n,-1);
        std::vector<Byte> ones,zeros;
        int bank[80];
        #pragma omp for schedule(dynamic,128)
        for (int i=0;i<size;i++) {
            int a=jobs[3*i],b=jobs[3*i+1],tile=jobs[3*i+2];
            int chr=bounds[4*tile],lo=bounds[4*tile+1],mid=bounds[4*tile+2]-lo,len=bounds[4*tile+3]-lo;
            int nr=0;
            double *out=results+8*i;
            for (int x : {a,b}) {
                const int* near=peers+(chr*n+x)*40;
                for (int q=0;q<40;q++) {
                    int r=near[q];
                    if (r>=0 && group[r]!=group[a] && group[r]!=group[b] && seen[r]!=i) {
                        seen[r]=i;
                        bank[nr++]=r;
                    }
                }
            }
            out[0]=nr;
            if (nr<20) continue;
            const Byte* first=genome+size_t(a)*sites+lo;
            const Byte* second=genome+size_t(b)*sites+lo;
            int t=0,v=0;
            #pragma omp simd reduction(+:t,v)
            for (int j=0;j<len;j++) {
                int both=(first[j]<2) & (second[j]<2);
                t+=both;v+=both*transversion[j+lo];
            }
            if (t-v<120 || v<35) continue;
            ones.assign(len,0); zeros.assign(len,0);
            for (int r=0;r<nr;++r) {
                const Byte* ref=genome+size_t(bank[r])*sites+lo;
                #pragma omp simd
                for (int j=0;j<len;++j) {
                    ones[j]+=(ref[j]==1);
                    zeros[j]+=(ref[j]==0);
                }
            }
            for (int j=0;j<len;++j) {
                if (first[j]>1 || second[j]>1) continue;
                int k=ones[j]+zeros[j];
                if (k<14 || ones[j]<2 || zeros[j]<2) continue;
                int agree=first[j]==second[j], obs=first[j]?ones[j]:zeros[j];
                int tv=transversion[j+lo];
                double score=agree?term[k][obs]:penalty;
                out[1+tv]+=1;
                out[3+tv]+=score;
                out[5+(j>=mid)]+=score;
                out[7]+=agree && (obs+.5)<=.1*(k+1);
            }
        }
    }
}
