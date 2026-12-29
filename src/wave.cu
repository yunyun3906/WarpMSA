// SPDX-License-Identifier: GPL-3.0-only
// Warp-tiled, integer, three-state profile alignment. Optional backend.
// Compile as CUDA C++17. The scalar reference is dp.cpp.
#include "common.hpp"
#include <cuda_runtime.h>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace exact {
namespace {
constexpr int R=32, C=64;
constexpr Score neg=-(Score(1)<<62);
struct Cell { Score d,h,v; };
struct Cut { Score start,more,credit; int live; unsigned mask; };
struct Out { int state; char rev[8193]; };

inline void check(cudaError_t e){
    if(e!=cudaSuccess) throw std::runtime_error(std::string("CUDA wave: ")+cudaGetErrorString(e));
}
struct Buffer {
    unsigned char* p=nullptr;
    explicit Buffer(size_t bytes){check(cudaMalloc(reinterpret_cast<void**>(&p),bytes));}
    Buffer(const Buffer&)=delete;
    Buffer& operator=(const Buffer&)=delete;
    ~Buffer(){if(p) cudaFree(p);}
};

std::vector<Cut> cuts(const Profile& p,const Scoring& s){
    std::vector<Cut> out(p.c.size());
    for(int i=1;i<=p.width();++i){
        const int* a=p.c[i].n;
        int t=a[TO]+a[TE], g=a[GO]+a[GE];
        int u=i==p.width()?p.rows:t+p.c[i+1].n[TO];
        unsigned bits=0;
        for(int k=0;k<=28;++k) if(a[k]) bits|=1u<<k;
        if(!bits) throw std::logic_error("empty wave column");
        out[i]={(p.rows-u-g)*s.go+g*s.ge+(u-t)*s.to+t*s.te,
                (p.rows-u)*s.ge+u*s.te,
                a[GO]*(s.ge-s.go)+a[TO]*(s.te-s.to),p.rows-t-g,bits};
    }
    return out;
}

__device__ __forceinline__ Score larger(Score x,Score y){return x>y?x:y;}
__device__ __forceinline__ Score prev_lane(Score v){
    return __shfl_up_sync(0xffffffffu,static_cast<long long>(v),1);
}
// Rotate each row independently to map cells on a diagonal to adjacent bytes.
__device__ __forceinline__ int pos(int i,int j,int m,int n){
    return ((i+j-2)%n)*m+i-1;
}

// Each warp consumes its north and west border, then publishes east and
// south. Adjacent tiles never run in the same grid, so a kernel boundary
// provides the cross-warp dependency barrier without relying on scheduling.
template<bool Pair>
__global__ void wave(int first,int front,int m,int n,const Col* a,const Col* b,
                     const Cut* xcut,const Cut* ycut,Cell* row,Cell* col,
                     unsigned char* trace,Out* result){
    const int ti=first+int(blockIdx.x), tj=front-ti;
    const int i0=ti*R, j0=tj*C;
    const int nr=min(R,m-i0), nc=min(C,n-j0);
    const int lane=int(threadIdx.x), i=i0+lane+1;
    const Cell* west=col+tj*(m+1);
    const Cell* north=row+ti*(n+1);
    const Cut x=lane<nr?xcut[i]:Cut{};
    Cell left=lane<nr?west[i]:Cell{};
    Cell diag{};
    if(lane<nr) diag=lane?west[i-1]:(j0?north[j0]:west[i0]);
    for(int t=0;t<nr+nc-1;++t){
        // All lanes participate, including the leading/trailing inactive lanes.
        Cell up={prev_lane(left.d),prev_lane(left.h),prev_lane(left.v)};
        int k=t-lane;
        if(lane>=nr || k<0 || k>=nc) continue;
        int j=j0+k+1;
        if(!lane) up=north[j];
        const Cut y=ycut[j];
        Score emit=0;
        if constexpr(Pair) emit=b[j].score[__ffs(int(x.mask))-1];
        else for(unsigned mask=x.mask;mask;mask&=mask-1){
            const int bit=__ffs(int(mask))-1;
            emit+=a[i].n[bit]*b[j].score[bit];
        }
        const Score h=diag.h+x.credit*y.live, v=diag.v+y.credit*x.live;
        const Score opt=larger(h,v);
        const unsigned dcode=diag.d>opt?0:((Pair?h>=v:h>v)?1:2);
        const bool cross=!Pair && i>1 && j>1;
        const bool vh=cross && left.v>=left.d, hv=cross && up.h>=up.d;
        const Score ho=(vh?left.v:left.d)+x.start*y.live, he=left.h+x.more*y.live;
        const Score vo=(hv?up.h:up.d)+y.start*x.live, ve=up.v+y.more*x.live;
        const unsigned hc=he>=ho?1:(vh?2:0), vc=ve>=vo?2:(hv?1:0);
        trace[pos(i,j,m,n)]=static_cast<unsigned char>(dcode|(hc<<2)|(vc<<4));
        left={larger(diag.d,opt)+emit,larger(ho,he),larger(vo,ve)};
        diag=up;
        if(k==nc-1 && j<n) col[(tj+1)*(m+1)+i]=left;
        if(lane==nr-1 && i<m) row[(ti+1)*(n+1)+j]=left;
        if(i==m && j==n)
            result->state=left.d>=larger(left.h,left.v)?0:(left.h>left.v?1:2);
    }
}

__global__ void backward(int m,int n,const unsigned char* trace,Out* out){
    int i=m,j=n,state=out->state,k=0;
    while(i && j){
        out->rev[k++]=state==0?'D':(state==1?'H':'V');
        int prev=(trace[pos(i,j,m,n)]>>(state*2))&3;
        i-=state!=1;
        j-=state!=2;
        state=prev;
    }
    while(i-->0) out->rev[k++]='V';
    while(j-->0) out->rev[k++]='H';
    out->rev[k]=0;
}
} // namespace

std::string wave_path(const Profile& a,const Profile& b,const Scoring& s,TraceStats& stat){
    const int m=a.width(),n=b.width();
    if(m<1 || n<1 || m>4096 || n>4096 || a.rows<1 || b.rows<1)
        throw std::invalid_argument("wave requires nonempty profiles, widths 1..4096");
    if((m+n)*(long double)a.rows*b.rows*std::max<Score>(-s.go,16000)*3>=-neg)
        throw std::overflow_error("outside conservative wave score domain");
    const int tr=(m+R-1)/R, tc=(n+C-1)/C;
    const size_t area=size_t(m)*n;
    const auto ca=cuts(a,s), cb=cuts(b,s);
    std::vector<Cell> top(n+1), west(m+1);
    top[0]=west[0]={0,neg,neg};
    Score h=0,v=0;
    for(int j=1;j<=n;++j){
        h+=b.c[j].score[j==1?TO:TE]*a.rows;
        top[j]={neg,j==n?neg:h,neg};
    }
    for(int i=1;i<=m;++i){
        v+=a.c[i].score[i==1?TO:TE]*b.rows;
        west[i]={neg,neg,i==m?neg:v};
    }
    // All intermediate arrays are 8-byte aligned. Trace occupies the tail.
    Buffer mem(sizeof(Col)*(m+n+2)+sizeof(Cut)*(m+n+2)
               +sizeof(Cell)*(tr*(n+1)+tc*(m+1))+sizeof(Out)+area);
    Col* da=reinterpret_cast<Col*>(mem.p);
    Col* db=da+m+1;
    Cut* dx=reinterpret_cast<Cut*>(db+n+1);
    Cut* dy=dx+m+1;
    Cell* row=reinterpret_cast<Cell*>(dy+n+1);
    Cell* col=row+tr*(n+1);
    Out* result=reinterpret_cast<Out*>(col+tc*(m+1));
    auto* trace=reinterpret_cast<unsigned char*>(result+1);
    auto copy=[](auto* dst,const auto& src){
        check(cudaMemcpy(dst,src.data(),src.size()*sizeof(*dst),cudaMemcpyHostToDevice));
    };
    copy(da,a.c); copy(db,b.c); copy(dx,ca); copy(dy,cb); copy(row,top); copy(col,west);
    check(cudaMemset(result,0,sizeof(Out)));
    for(int z=0;z<tr+tc-1;++z){
        const int lo=std::max(0,z-tc+1), count=std::min(z,tr-1)-lo+1;
        if(a.rows==1 && b.rows==1)
            wave<true><<<count,R>>>(lo,z,m,n,da,db,dx,dy,row,col,trace,result);
        else
            wave<false><<<count,R>>>(lo,z,m,n,da,db,dx,dy,row,col,trace,result);
        check(cudaGetLastError());
    }
    backward<<<1,1>>>(m,n,trace,result);
    check(cudaGetLastError());
    std::string path(m+n+1,'\0');
    check(cudaMemcpy(path.data(),result->rev,path.size(),cudaMemcpyDeviceToHost));
    path.resize(path.find('\0'));
    std::reverse(path.begin(),path.end());
    stat.cells+=area;
    stat.steps+=path.size();
    stat.full=std::max<uint64_t>(stat.full,area);
    stat.peak=std::max<uint64_t>(stat.peak,area);
    return path;
}
} // namespace exact

#ifdef EXACT_WAVE_SELFTEST
#include <iostream>
#include <random>
int main(){
    using namespace exact;
    std::mt19937 rng(1742);
    int tested=0;
    for(int mode=0;mode<2;++mode){
        Scoring s{};
        if(mode){
            s.go=-17001; s.ge=-1300; s.to=-923; s.te=-623;
            for(int i=0;i<24;++i) for(int j=0;j<24;++j)
                s.matrix[i][j]=i==j?3800:-(Score(rng()%3000)+501);
        }
        auto seq=[&](int len){
            std::string r(len,0);
            for(char& c:r) c=char(rng()%24);
            return leaf(r,s);
        };
        auto prof=[&](int len){
            int x=0,y=0;
            std::string p;
            for(int i=0;i<len;++i){
                char d=i?"DHV"[rng()%3]:'D';
                p+=d; x+=d!='H'; y+=d!='V';
            }
            return combine(seq(x),seq(y),p,s);
        };
        auto compare=[&](const Profile& a,const Profile& b){
            TraceStats cpu,gpu;
            auto ref=align_path(a,b,s,1ull<<32,cpu);
            auto got=wave_path(a,b,s,gpu);
            if(ref!=got || cpu.cells!=gpu.cells || gpu.steps!=cpu.steps){
                std::cerr<<"FAIL "<<mode<<" "<<a.width()<<"x"<<b.width()<<" rows "
                         <<a.rows<<","<<b.rows<<"\n"<<ref<<"\n"<<got<<"\n";
                throw std::runtime_error("wave traceback mismatch");
            }
            ++tested;
        };
        for(int m:{1,2,31,32,33,64,65,129,251})
            for(int n:{1,5,62,63,64,65,128,129,279}){
                compare(seq(m),seq(n));
                compare(seq(m),prof(n));
                compare(prof(m),prof(n));
            }
        if(mode){
            compare(prof(4096),prof(4096));
            compare(seq(1025),seq(2049));
        }
    }
    std::cout<<"wave paths verified: "<<tested<<"\n";
}
#endif
