// SPDX-License-Identifier: GPL-3.0-only
// Two-sided compressed residue graph. One writer per undirected edge.
#include <cuda_runtime.h>
#include <stdexcept>
#include <string>
#include <utility>
namespace warp_prob {
namespace {
void checked(cudaError_t e){
    if(e!=cudaSuccess)throw std::runtime_error(std::string("probability graph: ")+cudaGetErrorString(e));
}
template<class T>struct Buf {
    T *p=nullptr; size_t bytes=0;
    explicit Buf(size_t cnt):bytes(cnt*sizeof(T)){checked(cudaMalloc(&p,bytes));}
    Buf(const Buf&)=delete;
    ~Buf(){if(p)cudaFree(p);}
    void send(const T* src){checked(cudaMemcpy(p,src,bytes,cudaMemcpyHostToDevice));}
};
// Lists use global residue indices, grouped by source sequence. Advancing
// both cursors in ascending order preserves the scalar accumulation order.
__global__ void product(const int2* ends,const int *row,const int2* neighbors,
                        const double *val,double *result,int n){
    int k=int(blockIdx.x*blockDim.x+threadIdx.x);
    if(k>=n)return;
    const int2 e=ends[k];
    int u=row[e.x],v=row[e.y];
    const int ue=row[e.x+1],ve=row[e.y+1];
    double sum=val[k]+val[k];
    while(u<ue && v<ve){
        const int2 i=neighbors[u],j=neighbors[v];
        if(i.x==j.x)sum=__fma_rn(val[i.y],val[j.y],sum);
        u+=i.x<=j.x;
        v+=i.x>=j.x;
    }
    result[k]=sum;
}
__global__ void normalize(double* a,int count,int n){
    int i=int(blockIdx.x*blockDim.x+threadIdx.x);
    if(i<count)a[i]=__ddiv_rn(a[i],double(n));
}
}
void device_consistency(int sequences,int rows,int count,int rounds,const int* ends,const int* offsets,
                        const int* adj,double* values){
    if(!count || !rounds)return;
    Buf<int> e(2*size_t(count)),b(rows+1),a(4*size_t(count));
    Buf<double> v(count),w(count);
    e.send(ends);b.send(offsets);a.send(adj);v.send(values);
    const int grids=(count+127)/128;
    for(int pass=0;pass<rounds;pass++){
        product<<<grids,128>>>(reinterpret_cast<int2*>(e.p),b.p,reinterpret_cast<int2*>(a.p),v.p,w.p,count);
        checked(cudaGetLastError());
        normalize<<<grids,128>>>(w.p,count,sequences);
        checked(cudaGetLastError());
        std::swap(w.p,v.p);
    }
    checked(cudaMemcpy(values,v.p,v.bytes,cudaMemcpyDeviceToHost));
}
} // namespace warp_prob
