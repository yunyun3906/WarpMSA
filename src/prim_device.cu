// SPDX-License-Identifier: GPL-3.0-only
#include "prim_device.h"
#include <cuda_runtime.h>
#include <stdexcept>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace exacttree {
constexpr int block=128;
constexpr int choices=256;
constexpr int symbols=24;
constexpr int cap=(maxlen+31)/32;
constexpr Key inf=~Key(0);
inline void ck(cudaError_t code,const char* what){
    if(code!=cudaSuccess)throw std::runtime_error(std::string(what)+" : "+cudaGetErrorString(code));
}
#define CUDA_TRY(x) ck((x),#x)
template<class T>struct Device {
    T *p=nullptr;
    Device()=default;
    Device(const Device&)=delete;
    ~Device(){if(p)cudaFree(p);}
    void alloc(size_t n, Run& r){
        CUDA_TRY(cudaMalloc((void**)&p,n*sizeof(T))); r.bytes+=n*sizeof(T);
    }
    void upload(const std::vector<T>& h, Run& r, cudaStream_t s){
        alloc(h.size(),r);
        CUDA_TRY(cudaMemcpyAsync(p,h.data(),sizeof(T)*h.size(),cudaMemcpyHostToDevice,s));
    }
};
struct Control{
    cudaStream_t s=nullptr; cudaEvent_t start=nullptr,stop=nullptr;
    cudaGraph_t graph=nullptr; cudaGraphExec_t exe=nullptr;
    Control()=default;
    Control(const Control&)=delete;
    void open(){
        CUDA_TRY(cudaStreamCreateWithFlags(&s,cudaStreamNonBlocking));
        CUDA_TRY(cudaEventCreate(&start));CUDA_TRY(cudaEventCreate(&stop));
    }
    ~Control(){
        if(exe)cudaGraphExecDestroy(exe);
        if(graph)cudaGraphDestroy(graph);
        if(s)cudaStreamDestroy(s);
        if(start)cudaEventDestroy(start);
        if(stop)cudaEventDestroy(stop);
    }
};
struct View{
    const Word *len,*col,*ranks;
    Word *mask;
    Key *best,*partial,*edges;
    int *info;
    int n,pitch,rd,blocks;
    const Word *packed;
    const int *live;
    int count;
    bool bounds;
    const Word *slab,*offset,*hist;
    bool cache,tri;
    Key *counts;
    Word *visited;
    bool directed;
};
__device__ __forceinline__ Key smaller(Key a,Key b){return a<b?a:b;}
template<int B>
__device__ __forceinline__ Key min_block(Key x){
    __shared__ Key vals[B/32];
    int lane=threadIdx.x&31;
    // Unsigned 64-bit minimum as two exact warp reductions.
#if __CUDA_ARCH__ >= 800
    Word h=Word(x>>32);
    Word hi=__reduce_min_sync(0xffffffff,h);
    Word lo=__reduce_min_sync(0xffffffff,h==hi?Word(x):~0u);
    x=(Key(hi)<<32)|lo;
#else
    for(int s=16;s;s>>=1)x=smaller(x,__shfl_down_sync(0xffffffff,x,s));
#endif
    if(!lane)vals[threadIdx.x/32]=x;
    __syncthreads();
    if(threadIdx.x<32){
        x=lane<B/32?vals[lane]:inf;
        for(int s=(B/32)/2;s;s>>=1)x=smaller(x,__shfl_down_sync(0xffffffff,x,s));
    }
    return x;
}
__device__ __forceinline__ unsigned address(View a,int id) {
    return a.slab[id>>7]+(id&127);
}
__device__ __forceinline__ void make_mask(View a,int q){
    if(a.cache)a.mask+=a.offset[q];
    unsigned n=a.len[q], w=(n+31)/32;
    for(unsigned i=threadIdx.x;i<w*symbols;i+=blockDim.x)a.mask[i]=0;
    __syncthreads();
    for(unsigned i=threadIdx.x;i<n;i+=blockDim.x){
        unsigned c=(a.col[address(a,q)+(i/4)*128]>>(8*(i%4)))&255u;
        if(c<20)atomicOr(a.mask+symbols*(i/32)+c,1u<<(i%32));
    }
}
__global__ void make_all(View a){ make_mask(a,blockIdx.x); }
__global__ void commit(View a,int rounds){ a.info[0]+=rounds; }
__global__ void init(View a){
    if(!threadIdx.x){a.info[0]=0; a.info[1]=0;a.best[0]=0; a.info[2]=0;}
    if(!a.cache)make_mask(a,0);
}
__global__ void advance(View a){
    Key x=inf;
    for(int i=threadIdx.x;i<a.blocks;i+=blockDim.x)x=smaller(x,a.partial[i]);
    x=min_block<choices>(x);
    __shared__ int q;
    if(threadIdx.x==0){
        PairNumber p=unpackkey(x==inf?Key(1):x,a.n,a.tri); int i=p.a,j=p.b;
        int k=a.info[0];
        if(x==inf || x==0 || i<0 || i>=j || j>=a.n || k>=a.n-1 || (a.best[i]==0)==(a.best[j]==0)){
            a.info[2]=1;
            q=0;
        }else{
            q=a.best[i]==0?j:i;
            a.info[0]=k+1;
            a.info[1]=q;
            a.best[q]=0;
            a.edges[k]=x;
        }
    }
    __syncthreads();
    if(!a.cache && a.info[0]<a.n-1)make_mask(a,q);
}

// Stable compaction. The original sorted ID stays authoritative for
// deterministic ties, and for reading the current pivot's bit mask.
// One block scans the vertex list in order, only at epoch boundaries.
__global__ void select_live(View a,int *live,int expected) {
    __shared__ int counts[32];
    int lane=threadIdx.x%32, group=threadIdx.x/32,base=0;
    for(int i=0;i<a.n;i+=blockDim.x){
        int k=i+threadIdx.x;
        bool keep=(k<a.n && (a.visited?!a.visited[k]:a.best[k]!=0));
        unsigned ballot=__ballot_sync(0xffffffff,keep);
        if(lane==0)counts[group]=__popc(ballot);
        __syncthreads();
        if(group==0){
            int x=lane<blockDim.x/32?counts[lane]:0;
            for(int d=1;d<int(blockDim.x/32);d*=2){
                int prev=__shfl_up_sync(0xffffffff,x,d);
                if(lane>=d)x+=prev;
            }
            if(lane<blockDim.x/32)counts[lane]=x;
        }
        __syncthreads();
        int pos=base+(group==0?0:counts[group-1])+__popc(ballot&((1u<<lane)-1u));
        if(keep && pos<expected)live[pos]=k;
        base+=counts[blockDim.x/32-1];
        __syncthreads();
    }
    if(!threadIdx.x && base!=expected)a.info[2]=1;
}
__global__ void gather(View a,const int *live,Word* dst,int count){
    int t=blockIdx.x*blockDim.x+threadIdx.x;
    if(t>=count)return;
    int id=live[t];
    if(id<0||id>=a.n){atomicExch(a.info+2,1);return;}
    for(int j=blockIdx.y;j<((a.len[id]+3)/4);j+=gridDim.y)
        dst[address(a,t)+j*128]=a.col[address(a,id)+j*128];
}
// V is the complement of the bit vector of increases in the LCS row.
// The padded suffix contains only nonmatching symbols; its update is a no-op.
template<int W>
__device__ __forceinline__ unsigned lcs(const View& a,int v,int n,const Word* m,int words){
    Word x[W];
    #pragma unroll
    for(int j=0;j<W;++j) x[j]=~0u;
    for(int k=0;k<n;k+=4){
        Word chars=a.packed[(k/4)*128+v];
        #pragma unroll 4
        for(int i=0;i<4;++i){
            Word sym=(chars>>(i*8))&255u, cy=0;
            #pragma unroll
            for(int j=0;j<W;++j){
                Word old=x[j];
                Word hit=old & m[j*symbols+sym];
                Key sum=Key(old)+hit+cy;
                cy=Word(sum>>32);
                x[j]=Word(sum)|(old & ~m[j*symbols+sym]);
            }
        }
    }
    unsigned z=0;
    #pragma unroll
    for(int j=0;j<W;++j)if(j<words) z+=__popc(~x[j]);
    return z;
}
__device__ __forceinline__ int width(int w){return w<=8?w:w<=12?12:w<=16?16:w<=24?24:w<=32?32:w<=48?48:72;}
template<int MaxW>
__device__ __forceinline__ unsigned calc(const View& a,int v,int n,const Word* m,int w){
#define C(W) case W: return lcs<W>(a,v,n,m,w)
    switch(width(w)){
        C(1);C(2);C(3);C(4);C(5);C(6);C(7);C(8);
    }
    if constexpr(MaxW>8){
        switch(width(w)){ C(12);C(16);C(24); }
        if constexpr(MaxW>24){switch(width(w)){C(32);C(48);C(72);}}
    }
#undef C
    atomicExch(a.info+2,1);return 0;
}
template<int MaxW,bool Fuse,bool Direct=false>
__global__ void relax(View a,int offset){
    __shared__ Word m[MaxW*symbols];
    int q=0,t=blockIdx.x*blockDim.x+threadIdx.x;
    int k=0;
    if constexpr(Fuse){
        k=a.info[0]+offset;
        if(k){
            // For the edge (i,j) chosen at k-1 both best[] slots are
            // immutable throughout this launch. One is an older pivot's
            // frozen incoming edge (or the root sentinel); the other is
            // exactly the winning key. No thread writes to either slot.
            Key last=a.edges[k-1];
            if(!last || last==inf) {if(!t)atomicExch(a.info+2,1);return;}
            auto x=Direct?unpackkey(last>>1,a.n,false):unpackkey(last,a.n,a.tri);
            if(x.a<0 || x.a>=x.b || x.b>=a.n) {if(!t)atomicExch(a.info+2,1);return;}
            if constexpr(Direct)q=(last&1)?x.b:x.a;
            else {
                if((a.best[x.a]==last)==(a.best[x.b]==last)){if(!t)atomicExch(a.info+2,1);return;}
                q=(a.best[x.a]==last)?x.a:x.b;
            }
        }
    }else q=a.info[1];
    int v=(t<a.count && a.live)?a.live[t]:t;
    int len=a.len[q],w=(len+31)/32;
    const Word *qm=a.mask+(a.cache?a.offset[q]:0);
    for(int i=threadIdx.x;i<width(w)*symbols;i+=blockDim.x)
        m[i]=i<w*symbols?qm[i]:0;
    __syncthreads();
    Key key=0;
    if(t<a.count && unsigned(v)<unsigned(a.n)){
        if constexpr(Direct) {
            // No selection reads best[] in this specialization.
            if(v==q)a.best[v]=0;
            else key=a.best[v];
        }else if constexpr(Fuse) {
            // Exactly one owner per physical v. Never clear best[v].
            if(v==q)a.visited[v]=1;
            else if(!a.visited[v])key=a.best[v];
        }else key=a.best[v];
    }
    // All candidates for a given edge have identical direction in a round.
    // Make the direction LESS significant than every component of its key.
    auto candidate=[&](Word rank){
        if constexpr(Direct)return (packkey(rank,q,v,a.n,false)<<1)|Key(v>q);
        else return packkey(rank,q,v,a.n,a.tri);
    };
    bool bylength=false,compute=false;
    if(key){
        int n=a.len[v]; const Word* r=a.ranks+(n+len)*a.rd;
        if(r[min(len,n)]==~0u){atomicExch(a.info+2,1);}
        else if(!a.bounds||candidate(r[min(len,n)])<key){
            bylength=compute=true;
            if(a.hist && a.bounds) {
                // Each deletion or insertion changes the count vector's L1
                // norm by at most 1. Every common subsequence induces such
                // an edit script. This bound includes the full tie breaker.
                int d=0;
                #pragma unroll
                for(int j=0;j<5;++j)
                    d+=__vsadu4(a.hist[j*a.n+v],a.hist[j*a.n+q]);
                int ub=min(min(len,n),(len+n-d)/2);
                if(ub<0 || r[ub]==~0u) { atomicExch(a.info+2,1); compute=false; }
                else compute=candidate(r[ub])<key;
            }
            if(compute){
                unsigned l=calc<MaxW>(a,address(a,t),n,m,w);
                if(l>unsigned(min(len,n))) {atomicExch(a.info+2,1); l=0;}
                if(r[l]==~0u)atomicExch(a.info+2,1);
                else key=smaller(key,candidate(r[l]));
                a.best[v]=key;
            }
        }
    }
    if(a.counts) {
        int b=__popc(__ballot_sync(0xffffffff,bylength));
        int c=__popc(__ballot_sync(0xffffffff,compute));
        if(!(threadIdx.x%32)){
            atomicAdd(a.counts,Key(b));atomicAdd(a.counts+1,Key(c));
        }
    }
    key=min_block<block>(key?key:inf);
    if(threadIdx.x==0){
        if constexpr(Fuse){if(key!=inf)atomicMin(a.edges+k,key);}
        else a.partial[blockIdx.x]=key;
    }
}
void solve(const Input &h,Run &r){
    int d;CUDA_TRY(cudaGetDevice(&d));cudaDeviceProp prop{};
    CUDA_TRY(cudaGetDeviceProperties(&prop,d)); r.device=prop.name;
    Control ctl;ctl.open();auto stream=ctl.s;
    size_t avail,total;CUDA_TRY(cudaMemGetInfo(&avail,&total));
    size_t need=(h.lens.size()+h.cols.size()+h.ranks.size())*sizeof(Word)+size_t(h.n)*24+(1u<<20);
    const size_t more=(h.slab.size()+h.hist.size()+h.maskoffset.size())*sizeof(Word);
    need+=more;
    bool cache=!h.maskoffset.empty() && !std::getenv("EXACT_V2_NOCACHE") &&
        need+(size_t(512)<<20)+sizeof(Word)*(size_t(h.maskoffset.back())+h.cols.size()+h.n)<avail;
    if(cache)need+=sizeof(Word)*size_t(h.maskoffset.back());
    if(need+size_t(512)*1024*1024>avail)throw std::runtime_error("GPU memory guard");
    int blocks=(h.n+block-1)/block;
    const char* no_graph=std::getenv("EXACT_ABLATE_GRAPH");
    const char* no_bounds=std::getenv("EXACT_ABLATE_BOUND");
    const bool compact=!std::getenv("EXACT_ABLATE_PACK") && h.n>=24576 &&
        need+h.cols.size()*sizeof(Word)+size_t(h.n)*sizeof(int)+(size_t(512)<<20)<avail;
    Device<Word>len,col,ranks,mask,packed;Device<int>live;
    if(compact){packed.alloc(h.cols.size(),r);live.alloc(h.n,r);}Device<Key> best,partial,edges;Device<int> info;
    len.upload(h.lens,r,stream);col.upload(h.cols,r,stream);ranks.upload(h.ranks,r,stream);
    Device<Word>slab,offset,hist,visited; Device<Key>counts;
    const bool fuse=cache&&!std::getenv("EXACT_V2_SEPARATE");
    // rank < 2^21-1 leaves room for both reserved sentinels.
    const bool direct=fuse && !h.tri && h.values.size()<(1u<<21) && !std::getenv("EXACT_V2_FREEZE");
    if(fuse&&!direct){visited.alloc(h.n,r); CUDA_TRY(cudaMemsetAsync(visited.p,0,h.n*sizeof(Word),stream));}
    slab.upload(h.slab,r,stream);
    if(cache)offset.upload(h.maskoffset,r,stream);
    if(!h.hist.empty())hist.upload(h.hist,r,stream);
    if(std::getenv("EXACT_V2_COUNT")){
        counts.alloc(2,r);CUDA_TRY(cudaMemsetAsync(counts.p,0,2*sizeof(Key),stream));
    }
    mask.alloc(cache?h.maskoffset.back():cap*symbols,r); best.alloc(h.n,r); partial.alloc(blocks,r); edges.alloc(h.n-1,r);info.alloc(3,r);
    CUDA_TRY(cudaMemsetAsync(best.p,0xff,h.n*sizeof(Key),stream));
    if(fuse)CUDA_TRY(cudaMemsetAsync(edges.p,0xff,(h.n-1)*sizeof(Key),stream));
    View a{len.p,col.p,ranks.p,mask.p,best.p,partial.p,edges.p,info.p,h.n,h.pitch,h.rd,blocks,col.p,nullptr,h.n,!no_bounds,slab.p,offset.p,hist.p,cache,h.tri,counts.p,visited.p,direct};
    CUDA_TRY(cudaEventRecord(ctl.start,stream));
    if(cache)make_all<<<h.n,128,0,stream>>>(a);
    init<<<1,choices,0,stream>>>(a);
    const bool tiny=h.max_length<=256 && !std::getenv("EXACT_V2_WIDE");
    CUDA_TRY(cudaGetLastError());
    auto step=[&](int off){
        if(fuse){
            if(direct) {
                if(tiny)relax<8,true,true><<<a.blocks,block,0,stream>>>(a,off);
                else if(h.max_length<=768&&!std::getenv("EXACT_V2_WIDE"))relax<24,true,true><<<a.blocks,block,0,stream>>>(a,off);
                else relax<72,true,true><<<a.blocks,block,0,stream>>>(a,off);
            }
            else if(tiny)relax<8,true><<<a.blocks,block,0,stream>>>(a,off);
            else relax<72,true><<<a.blocks,block,0,stream>>>(a,off);
        }else{
            if(tiny)relax<8,false><<<a.blocks,block,0,stream>>>(a,0);
            else relax<72,false><<<a.blocks,block,0,stream>>>(a,0);
            advance<<<1,choices,0,stream>>>(a);
        }
    };
    constexpr int batch=128;
    int k=0,epochs=0;
    while(k<h.n-1){
        if(k && compact){
            int remaining=h.n-k-(fuse?0:1);
            select_live<<<1,512,0,stream>>>(a,live.p,remaining);
            gather<<<dim3((remaining+127)/128,16),128,0,stream>>>(a,live.p,packed.p,remaining);
            a.live=live.p; a.packed=packed.p; a.count=remaining;
            a.blocks=(remaining+block-1)/block;
        }
        ++epochs;
        int end=h.n-1;
        if(compact&&end-k>12288)end=k+std::max(4096,((h.n-k)/6/batch)*batch);
        if(!no_graph && end-k>=batch){
            CUDA_TRY(cudaStreamBeginCapture(stream,cudaStreamCaptureModeThreadLocal));
            for(int i=0;i<batch;++i)step(i);
            if(fuse)commit<<<1,1,0,stream>>>(a,batch);
            CUDA_TRY(cudaStreamEndCapture(stream,&ctl.graph));
#if CUDART_VERSION >= 12000
            CUDA_TRY(cudaGraphInstantiate(&ctl.exe,ctl.graph,0));
#else
            CUDA_TRY(cudaGraphInstantiate(&ctl.exe,ctl.graph,nullptr,nullptr,0));
#endif
            for(;k+batch<=end;k+=batch){
                CUDA_TRY(cudaGraphLaunch(ctl.exe,stream));
                if((k&4095)==0)CUDA_TRY(cudaStreamSynchronize(stream));
            }
            CUDA_TRY(cudaGraphExecDestroy(ctl.exe));ctl.exe=nullptr;
            CUDA_TRY(cudaGraphDestroy(ctl.graph));ctl.graph=nullptr;
        }
        int start=k;
        for(;k<end;++k){step(k-start); if((k&4095)==0)CUDA_TRY(cudaStreamSynchronize(stream));}
        if(fuse && end>start)commit<<<1,1,0,stream>>>(a,end-start);
        if(k<h.n-1)CUDA_TRY(cudaStreamSynchronize(stream));
    }
    CUDA_TRY(cudaGetLastError());
    CUDA_TRY(cudaEventRecord(ctl.stop,stream));
    int state[3]={};
    r.edges.resize(h.n-1);
    CUDA_TRY(cudaMemcpyAsync(state,info.p,sizeof(state),cudaMemcpyDeviceToHost,stream));
    CUDA_TRY(cudaMemcpyAsync(r.edges.data(),edges.p,sizeof(Key)*r.edges.size(),cudaMemcpyDeviceToHost,stream));
    CUDA_TRY(cudaStreamSynchronize(stream));
    if(state[0]!=h.n-1||state[2])throw std::runtime_error("Prim device invariant");
    if(direct){
        std::vector<unsigned char> used(h.n,0);
        used[0]=1;
        for(Key& k:r.edges){
            if(!k || k==inf)throw std::runtime_error("invalid directed minimum");
            auto e=unpackkey(k>>1,h.n,false);
            int v=(k&1)?e.b:e.a,u=(k&1)?e.a:e.b;
            if(e.a<0||e.a>=e.b||e.b>=h.n||used[v]||!used[u])
                throw std::runtime_error("directed edge inconsistent with cut");
            used[v]=1;k>>=1;
        }
    }
    float elapsed; CUDA_TRY(cudaEventElapsedTime(&elapsed,ctl.start,ctl.stop));
    Key count[2]={};
    if(counts.p)CUDA_TRY(cudaMemcpy(count,counts.p,sizeof(count),cudaMemcpyDeviceToHost));
    size_t up=sizeof(Word)*(h.lens.size()+h.cols.size()+h.ranks.size()+h.slab.size()+h.hist.size()+(cache?h.maskoffset.size():0));
    std::fprintf(stderr,"TREE_IO h2d=%zu d2h=%zu columns=%zu flat=%zu mask_cache=%d tiny=%d tri=%d hist=%d length_pass=%llu computed=%llu\n",
        up,3*sizeof(int)+(h.n-1)*sizeof(Key)+(counts.p?sizeof(count):0),h.cols.size()*sizeof(Word),sizeof(Word)*size_t(h.pitch)*((h.max_length+3)/4),
        int(cache),int(tiny),int(h.tri),int(hist.p!=nullptr),count[0],count[1]);
    r.gpu_ms=elapsed; r.engine=std::string(direct?"prim_v71_direct":fuse?"prim_v71_frozen":"prim_v71_pair")+(cache?"_cache":"_single")+(h.tri?"_tri":"_bits")+(compact?"_packed":"_dense")+(no_graph?"_plain":"_graph")+(no_bounds?"_nobound":"_bounded")+"_e"+std::to_string(epochs); r.iterations=state[0];
}
}

namespace exact {
bool cuda_available(){
    int count=0;
    return cudaGetDeviceCount(&count)==cudaSuccess && count>0;
}
}
