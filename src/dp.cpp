// SPDX-License-Identifier: GPL-3.0-only
// Exact affine profile DP. See NOTICE.md for scientific provenance.
#include "common.hpp"
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512BW__) && defined(__AVX512VL__)
#include <immintrin.h>
#define EXACT_AVX512
#endif

namespace exact {
bool vectorize=true;
namespace {
constexpr Score minus_inf=-(Score(1)<<62);
struct Triple { Score d,h,v; };
struct Boundary {
    Score open,more,credit;
    int live;
};
// Factor a gap transition into a function of the cut and the other
// column's residue count. No pair-dependent gap arrays are needed.
inline Boundary boundary(const Profile& p,int i,const Scoring& s){
    const int* n=p.c[i].n;
    int tail=n[TO]+n[TE];
    int term=i==p.width()?p.rows:tail+p.c[i+1].n[TO];
    int internal=n[GO]+n[GE];
    int start=p.rows-term-internal;
    return {start*s.go+internal*s.ge+(term-tail)*s.to+tail*s.te,
            (p.rows-term)*s.ge+term*s.te,n[GO]*(s.ge-s.go)+n[TO]*(s.te-s.to),
            p.rows-tail-internal};
}
#ifdef EXACT_AVX512
#include "simd.hpp"
#endif
struct Solver {
    const Profile &a,&b;
    const Scoring& s;
    int m,n;
    std::vector<Boundary> cuts;
    std::vector<Triple> row;
    std::vector<Score> products;
    Solver(const Profile& x,const Profile& y,const Scoring& score):
        a(x),b(y),s(score),m(x.width()),n(y.width()),cuts(n+1),row(n+1),products(n+1){
        row[0]={0,minus_inf,minus_inf};
        Score h=0;
        for(int j=1;j<=n;++j){
            cuts[j]=boundary(b,j,s);
            h+=b.c[j].score[j==1?TO:TE]*a.rows;
            row[j]={minus_inf,j==n?minus_inf:h,minus_inf};
        }
    }

    template<bool Pair,bool Save>
    void step(int i,unsigned char* dst,int last,int first=1){
        const Boundary x=boundary(a,i,s);
        auto &col=a.c[i];
        // Sparse dot product. Unit rows never need an accumulation.
        int ix[29], nz=0;
        for(int k=0;k<=28;++k) if(col.n[k]) ix[nz++]=k;
        if(!nz) throw std::logic_error("empty column");
        if constexpr(!Pair){
            if(nz>1){
                for(int j=first;j<=last;++j){
                    Score sum=0;
                    for(int k=0;k<nz;++k) sum+=col.n[ix[k]]*b.c[j].score[ix[k]];
                    products[j]=sum;
                }
            }
        }
        Triple diag=row[first-1];
        Triple left={minus_inf,minus_inf,i==m || first>1?minus_inf:
                     (i==1?0:diag.v)+col.score[i==1?TO:TE]*b.rows};
        row[first-1]=left;
        for(int j=first;j<=last;++j){
            const Boundary &y=cuts[j];
            const Triple up=row[j];
            Score emit;
            if constexpr(Pair) emit=b.c[j].score[ix[0]];
            else emit=nz==1?col.n[ix[0]]*b.c[j].score[ix[0]]:products[j];
            // At D, two singletons prefer H on H/V ties. All other
            // alignments use V first. H and V prefer their own extension.
            const Score fromH=diag.h+x.credit*y.live, fromV=diag.v+y.credit*x.live;
            const bool hfirst=Pair?fromH>=fromV:fromH>fromV;
            Score best=std::max(fromH,fromV);
            unsigned dcode=diag.d>best?0:(hfirst?1:2);
            Score d=std::max(diag.d,best)+emit;
            const bool cross=!Pair && i>1 && j>1;
            Score ho=(cross?std::max(left.d,left.v):left.d)+x.open*y.live;
            Score he=left.h+x.more*y.live;
            Score vo=(cross?std::max(up.d,up.h):up.d)+y.open*x.live;
            Score ve=up.v+y.more*x.live;
            if constexpr(Save){
                unsigned hc=he>=ho?1:(cross && left.v>=left.d?2:0);
                unsigned vc=ve>=vo?2:(cross && up.h>=up.d?1:0);
                dst[j-first]=static_cast<unsigned char>(dcode|(hc<<2)|(vc<<4));
            }
            row[j]=left={d,std::max(ho,he),std::max(vo,ve)};
            diag=up;
        }
    }

    template<bool Pair>
    std::string solve(size_t threshold,TraceStats& stat){
        const size_t area=size_t(n)*m;
        stat.cells+=area;
        stat.full=std::max<uint64_t>(stat.full,area);
        // Store score rows at multiples of k, regenerate earlier strips
        // only up to the rightmost column that the traceback can visit.
        int k=m;
        if(area>threshold) k=std::min(m,std::max(1,int(std::ceil(std::sqrt(double(m)*sizeof(Triple))))));
        int blocks=(m-1)/k+1;
        if(blocks>1) stat.blocked++;
        const size_t saved=size_t(blocks-1)*(n+1);
        const size_t local=size_t(k)*n;
        stat.peak=std::max<uint64_t>(stat.peak,local+saved*sizeof(Triple));
        auto trace=std::make_unique_for_overwrite<unsigned char[]>(local);
        std::vector<Triple> snapshots(saved);
        for(int block=0;block+1<blocks;++block){
            std::copy(row.begin(),row.end(),snapshots.begin()+size_t(block)*(n+1));
            for(int i=block*k+1;i<=(block+1)*k;++i) step<Pair,false>(i,nullptr,n);
        }
        std::string path;
        path.reserve(size_t(m)+n);
        int i=m,j=n;
        int state=-1;
        for(int strip=blocks-1;strip>=0 && i && j;--strip){
            const int base=strip*k;
            if(strip<blocks-1){
                std::copy_n(snapshots.data()+size_t(strip)*(n+1),n+1,row.data());
                stat.extra+=size_t(i-base)*j;
            }
            for(int r=base+1;r<=i;++r)
                step<Pair,true>(r,trace.get()+size_t(r-base-1)*n,j);
            if(state<0){
                auto end=row[n];
                state=end.d>=std::max(end.h,end.v)?0:(end.h>end.v?1:2);
            }
            while(i>base && j>0){
                path.push_back("DHV"[state]);
                unsigned byte=trace[size_t(i-base-1)*n+j-1];
                i-=state!=1;
                j-=state!=2;
                state=(byte>>(2*state))&3;
            }
        }
        path.append(i,'V');
        path.append(j,'H');
        std::reverse(path.begin(),path.end());
        stat.steps+=path.size();
        return path;
    }
};
} // namespace

std::string align_path(const Profile& a,const Profile& b,const Scoring& s,size_t limit,TraceStats& stat){
    // Bound true and unreachable-state scores with headroom for gap corrections.
    const int64_t span=int64_t(a.width())+b.width();
    if(span>=INT32_MAX || span*(long double)a.rows*b.rows*std::max<Score>(-s.go,16000)*3 >= -minus_inf)
        throw std::overflow_error("outside conservative int64 DP score domain");
#ifdef EXACT_AVX512
    if(vectorize && b.width()>=8 && size_t(a.width())*((b.width()+7)&~7)<=limit){
        thread_local VectorRows work;
        return a.rows==1 && b.rows==1?work.run<true>(a,b,s,stat):work.run<false>(a,b,s,stat);
    }
#endif
    Solver dp(a,b,s);
    return a.rows==1 && b.rows==1?dp.solve<true>(limit,stat):dp.solve<false>(limit,stat);
}
// Guided realignment on the original coordinate system of a split MSA.
// Ranges use count-of-consumed-columns including the sentinel at index 0.
// A row stores directions only for reachable columns.
std::string guided_path(const Profile& a,const Profile& b,const Scoring& s,
                        const std::vector<int>& ma,const std::vector<int>& mb){
    const int m=a.width(),n=b.width(),r=50;
    std::vector<int> lo(m+2,n+2),hi(m+2,0);
    int v=0,w=0;
    for(int x=0;x<=std::max(ma.back(),mb.back());++x){
        v+=v<=m && ma[v]==x;
        w+=w<=n && mb[w]==x;
        lo[v]=std::min(lo[v],w-r);
        hi[v]=std::max(hi[v],w+r);
        if(v>r) hi[v-r]=std::max(hi[v-r],w);
        if(v+r<=m) lo[v+r]=std::min(lo[v+r],w);
    }
    std::vector<size_t> offset(m+2);
    for(int i=1;i<=m;++i){
        lo[i]=i<=r?1:std::max(lo[i],1);
        hi[i]=i>=v-r?n:std::min(hi[i],n);
        if(lo[i]>hi[i]) throw std::logic_error("empty guided row");
        offset[i+1]=offset[i]+size_t(hi[i]-lo[i]+1);
    }
    std::vector<unsigned char> tr(offset.back());
    Solver dp(a,b,s);
    for(int i=1;i<=m;++i){
        if(i>1) for(int j=hi[i-1]+1;j<=hi[i];++j)
            dp.row[j]={minus_inf,minus_inf,minus_inf};
        dp.step<false,true>(i,tr.data()+offset[i],hi[i],lo[i]);
    }
    Triple t=dp.row[n];
    int state=t.d>=std::max(t.h,t.v)?0:(t.h>t.v?1:2);
    std::string path;
    int i=m,j=n;
    while(i && j){
        if(j<lo[i] || j>hi[i]) throw std::logic_error("invalid guided traceback");
        unsigned dir=tr[offset[i]+j-lo[i]];
        path.push_back("DHV"[state]);
        i-=state!=1; j-=state!=2;
        state=(dir>>(2*state))&3;
    }
    path.append(i,'V'); path.append(j,'H');
    std::reverse(path.begin(),path.end());
    return path;
}
} // namespace exact
