// SPDX-License-Identifier: GPL-3.0-or-later
// Layer-wise Neumann cosine transform. The fast path uses the platform BLAS.
#include <cstddef>
#ifdef COOLING_ACCELERATE
#include <Accelerate/Accelerate.h>
#elif defined(COOLING_CBLAS)
#include <cblas.h>
#endif

namespace valley {
void product(int m,int n,int k,const double* a,const double* b,double* dest)
{
#if defined(COOLING_ACCELERATE) || defined(COOLING_CBLAS)
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,m,n,k,
                1.0,a,k,b,n,0.0,dest,n);
#else
    for(int i=0;i<m;i++) {
        for(int j=0;j<n;j++) dest[i*n+j]=0;
        for(int r=0;r<k;r++) {
            double c=a[i*k+r];
            for(int j=0;j<n;j++) dest[i*n+j]+=c*b[r*n+j];
        }
    }
#endif
}
}
