// SPDX-License-Identifier: GPL-3.0-or-later
// Apply PCG to the original OpenFOAM pressure matrix. Only the preconditioner
// replaces the conductances by their horizontal means. No pressure reference
// at a physical boundary. Remove the single constant nullspace instead.
#pragma once
#include <algorithm>
#include <numeric>
#include <vector>
#include <stdexcept>
#include <cmath>

namespace valley {
void product(int m,int n,int k,const double* a,const double* b,double* dest);

class Neumann {
    using Vec=std::vector<double>;
    using Ids=std::vector<int>;
    static constexpr int w=96, h=13, l=w*w, n=l*h;
    Ids index=Ids(n), toCell=Ids(n), edgeMap;
    Vec v=Vec(n), x=Vec(n), y=Vec(n), z=Vec(n);
    Vec diag=Vec(n), inverse=Vec(n), lower=Vec(n), vertical=Vec(n);
    Vec mat=Vec(l), tr=Vec(l), temp=Vec(n), work=Vec(n);
    Vec p=Vec(n), f=Vec(n), residual=Vec(n), pre=Vec(n), dir=Vec(n), ad=Vec(n);
    Vec lambda=Vec(w);
    static void check(bool valid,const char* why)
    {
        if(!valid) throw std::runtime_error(why);
    }
    static double centre(Vec& a)
    {
        double shift=std::accumulate(a.begin(),a.end(),0.0)/n;
        for(auto& t:a) t-=shift;
        return shift;
    }
    static double dot(const Vec& a,const Vec& b)
    {
        return std::inner_product(a.begin(),a.end(),b.begin(),0.0);
    }
    void apply(const Vec& u,Vec& r)
    {
        // Positive matrix is minus the native implicit pressure Laplacian.
        for(int k=0;k<n;k++) r[k]=diag[k]*u[k];
        for(int k=0;k<n-1;k++) r[k]-=x[k]*u[k+1];
        for(int k=1;k<n;k++) r[k]-=x[k-1]*u[k-1];
        for(int k=0;k<n-w;k++) r[k]-=y[k]*u[k+w];
        for(int k=w;k<n;k++) r[k]-=y[k-w]*u[k-w];
        for(int k=0;k<n-l;k++) r[k]-=z[k]*u[k+l];
        for(int k=l;k<n;k++) r[k]-=z[k-l]*u[k-l];
    }
    void transform(const Vec& a,Vec& out,bool forward)
    {
        const double* left=forward?mat.data():tr.data();
        const double* right=forward?tr.data():mat.data();
        product(h*w,w,w,a.data(),right,temp.data());
        for(int k=0;k<h;k++) product(w,w,w,left,temp.data()+k*l,out.data()+k*l);
    }
    void solveMeanLayers(const Vec& r,Vec& dst)
    {
        transform(r,work,true);
        // Thomas solve for every horizontal mode. Pin the bottom of the
        // spatially uniform mode and remove the arbitrary constant afterwards.
        work[0]=0;
        for(int j=0;j<l;j++) work[j]*=inverse[j];
        for(int j=l;j<n;j++) work[j]=(work[j]+vertical[j-l]*work[j-l])*inverse[j];
        for(int j=n-l-1;j>=0;j--) work[j]+=lower[j]*work[j+l];
        transform(work,dst,false);
        centre(dst);
    }
    void matrix(const Foam::fvScalarMatrix& a)
    {
        const auto& g=a.upper();
        const auto& d=a.diag();
        for(int k=0;k<n;k++) diag[k]=-d[toCell[k]];
        double* e[3]={x.data(),y.data(),z.data()};
        for(int k=0;k<g.size();k++) {
            int m=edgeMap[k];
            check(g[k]>0,"Non-positive pressure conductance");
            e[m/n][m%n]=g[k];
        }
        double down=0.0;
        for(int k=0;k<h;k++) {
            int j=k*l;
            double X=std::accumulate(x.begin()+j,x.begin()+j+l,0.0)/(l-w);
            double Y=std::accumulate(y.begin()+j,y.begin()+j+l,0.0)/(l-w);
            double Z=std::accumulate(z.begin()+j,z.begin()+j+l,0.0)/l;
            for(int q=0;q<l;q++) {
                int i=j+q;
                double b=lambda[q%w]*X+lambda[q/w]*Y+down+Z;
                if(k) b-=down*lower[i-l];
                inverse[i]=i?1.0/b:0;
                lower[i]=Z*inverse[i];
                vertical[i]=Z;
            }
            down=Z;
        }
    }
    double maximum(const Vec& a) const
    {
        double m=0.0;
        for(int k=0;k<n;k++) m=std::max(m,std::abs(a[k])*v[k]);
        return m;
    }

public:
    explicit Neumann(const Foam::fvMesh& mesh)
    {
        check(mesh.nCells()==n && mesh.nInternalFaces()==3*n-2*w*h-l,"Grid shape");
        const auto& C=mesh.C();
        auto low=Foam::gMin(C.primitiveField());
        Ids count(l,0);
        const auto& vol=mesh.V();
        for(int i=0;i<n;i++) {
            double col=(C[i].x()-low.x())/250.0;
            double row=(C[i].y()-low.y())/250.0;
            int a=std::lround(col),b=std::lround(row);
            check(a>=0 && a<w && b>=0 && b<w && std::abs(col-a)<.2 && std::abs(row-b)<.2,"Mesh spacing");
            int j=a+w*b;
            check(count[j]<h,"Column overflow");
            toCell[j+l*count[j]++]=i;
        }
        for(int j=0;j<l;j++) {
            check(count[j]==h,"Missing cells");
            int level[h];
            for(int k=0;k<h;k++) level[k]=toCell[j+l*k];
            std::sort(level,level+h,[&](int a,int b){return C[a].z()<C[b].z();});
            for(int k=0;k<h;k++) {
                int i=j+l*k;
                toCell[i]=level[k];
                index[level[k]]=i;
                v[i]=1.0/vol[level[k]];
            }
        }
        const auto& own=mesh.owner();
        const auto& nei=mesh.neighbour();
        Ids seen(3*n,0);
        for(int k=0;k<nei.size();k++) {
            int a=index[own[k]], b=index[nei[k]];
            if(a>b) std::swap(a,b);
            int off=b-a, m=-1;
            if(off==1 && a%w<w-1) m=a;
            if(off==w && (a/w)%w<w-1) m=a+n;
            if(off==l) m=a+2*n;
            check(m>=0 && seen[m]++==0,"Non-rectangular adjacency");
            edgeMap.push_back(m);
        }
        const double pi=std::acos(-1.0);
        for(int i=0;i<w;i++) {
            lambda[i]=2-2*std::cos(pi*i/w);
            double scale=std::sqrt((i?2.:1.)/w);
            for(int j=0;j<w;j++) tr[j*w+i]=mat[i*w+j]=scale*std::cos(pi*i*(j+.5)/w);
        }
    }

    int solve(const Foam::fvScalarMatrix& a,Foam::volScalarField& field,
              double tol,bool update)
    {
        if(update) matrix(a);
        const auto& raw=a.source();
        auto& dst=field.primitiveFieldRef();
        for(int k=0;k<n;k++) {
            p[k]=dst[toCell[k]];
            f[k]=-raw[toCell[k]];
        }
        check(std::abs(centre(f))<1e-5,"Unbalanced pressure RHS");
        centre(p);
        apply(p,ad);
        for(int k=0;k<n;k++) residual[k]=f[k]-ad[k];
        double last=0;
        int iter=0;
        while(maximum(residual)>tol) {
            check(iter<120,"Pressure did not converge");
            centre(residual);
            solveMeanLayers(residual,pre);
            double t=dot(residual,pre);
            double beta=iter?t/last:0;
            if(!iter) dir=pre;
            else for(int k=0;k<n;k++) dir[k]=pre[k]+beta*dir[k];
            apply(dir,ad);
            double alpha=t/dot(dir,ad);
            check(std::isfinite(alpha) && t>0 && alpha>0,"Indefinite pressure matrix");
            last=t;
            for(int k=0;k<n;k++) {
                p[k]+=alpha*dir[k];
                residual[k]-=alpha*ad[k];
            }
            ++iter;
        }
        centre(p);
        for(int i=0;i<n;i++) dst[toCell[i]]=p[i];
        field.correctBoundaryConditions();
        return iter;
    }
};
}
