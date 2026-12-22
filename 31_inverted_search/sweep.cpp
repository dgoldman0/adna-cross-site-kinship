// Packed, exact per-window mismatch counts. Every pair owns its output row.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <vector>
using U = uint64_t;
using I = uint32_t;
extern "C" int sweep(int people, int tiles, int words, int cap, int workers, const U *bits,
                     const int *bounds, const int *chr, const int *full, I *count,
                     I *audit, I *hits) {
    std::atomic<int> size{0};
    #pragma omp parallel num_threads(workers)
    {
        std::vector<I> n(tiles), d(tiles);
        #pragma omp for schedule(dynamic,1)
        for (int a=0;a<people;++a) for (int b=a+1;b<people;++b) {
            int row=a*(2*people-a-1)/2+b-a-1;
            I *out=count+row*22*4, *tests=audit+row*22;
            I tn=0,td=0;
            for (int mode=0;mode<2;++mode) {
                const U *left=bits+size_t(a)*2*words,*right=bits+size_t(b)*2*words;
                for (int k=0;k<tiles;++k) {
                    I overlap=0, mismatch=0;
                    int t=mode*tiles+k;
                    #pragma omp simd reduction(+:overlap,mismatch)
                    for (int w=bounds[t];w<bounds[t+1];++w) {
                        U mask=left[w]&right[w];
                        overlap+=__builtin_popcountll(mask);
                        mismatch+=__builtin_popcountll(mask&(left[w+words]^right[w+words]));
                    }
                    I *cell=out+chr[k]*4+2*mode;
                    cell[0]+=overlap;
                    cell[1]+=mismatch;
                    if (!mode) {
                        tn+=overlap; td+=mismatch;
                        n[k]=overlap; d[k]=mismatch;
                    }
                }
            }
            for (int k=0;k+1<tiles;++k) {
                if (!full[k] || n[k]+n[k+1]<120) continue;
                int c=chr[k];
                I m=tn-out[4*c];
                if (m<10000) continue;
                ++tests[c];
                double p=double(td-out[4*c+1])/m;
                I nn=n[k]+n[k+1], dd=d[k]+d[k+1];
                if (p>0 && p<1 && p*nn-dd>=3.75*std::sqrt(nn*p*(1-p))) {
                    int h=size++;
                    if (h<cap) {
                        I *v=hits+5*h;
                        v[0]=a;v[1]=b;v[2]=k;v[3]=nn;v[4]=dd;
                    }
                }
            }
        }
    }
    return size;
}
