// SPDX-License-Identifier: GPL-3.0-only
// Included inside dp.cpp after Boundary. Requires AVX-512F/BW/DQ/VL.
// Compute D and V for eight columns simultaneously. H becomes an
// inclusive max scan after subtracting cumulative extension penalties.
// Tied openings must NOT replace an existing gap: store the predecessor
// by comparing to the EXCLUSIVE running max. Padding is never traced.
using Vec=__m512i;
inline Vec splat(Score x){return _mm512_set1_epi64(x);}
inline Vec vmax(Vec x,Vec y){return _mm512_max_epi64(x,y);}
inline Vec plusv(Vec x,Vec y){return _mm512_add_epi64(x,y);}
inline Vec mul(Vec x,Vec y){return _mm512_mullo_epi64(x,y);}
inline Vec preceding(Vec left,Vec v){return _mm512_alignr_epi64(v,left,7);}
inline Vec inclusive(Vec v){
    v=vmax(v,_mm512_mask_alignr_epi64(v,0xfe,v,v,7));
    v=vmax(v,_mm512_mask_alignr_epi64(v,0xfc,v,v,6));
    return vmax(v,_mm512_mask_alignr_epi64(v,0xf0,v,v,4));
}
struct VectorRows {
    // Recycle the column transpose within a worker, keeping each row contiguous.
    std::vector<Score> scratch;
    std::vector<unsigned char> trace;
    template<bool Pair>
    std::string run(const Profile& a,const Profile& b,const Scoring& s,TraceStats& stats){
        int m=a.width(),n=b.width(), pitch=(n+7)&~7;
        size_t bytes=size_t(pitch)*m;
        trace.resize(bytes);
        scratch.resize(size_t(37)*pitch);
        Score* p=scratch.data();
        auto plane=[&](int k){return p+size_t(k)*pitch;};
        auto ld=[&](int k,int j){return _mm512_loadu_si512(plane(k)+j);};
        auto st=[&](int k,int j,Vec v){_mm512_storeu_si512(plane(k)+j,v);};
        enum {Live=29,Accum,Open,More,Credit,D,H,V};
        Score count=0,h=0;
        for(int j=0;j<pitch;++j){
            // Repeat the last real column for initialized, masked-off lanes.
            int col=std::min(j+1,n);
            auto cut=boundary(b,col,s);
            for(int k=0;k<29;++k) plane(k)[j]=b.c[col].score[k];
            plane(Live)[j]=j<n?cut.live:0;
            plane(Accum)[j]=(count+=plane(Live)[j]);
            plane(Open)[j]=cut.open; plane(More)[j]=cut.more; plane(Credit)[j]=cut.credit;
            h+=b.c[col].score[j==0?TO:TE]*a.rows;
            plane(D)[j]=plane(V)[j]=minus_inf;
            plane(H)[j]=j>=n-1?minus_inf:h;
        }
        Score edge=0;
        const Vec zero=splat(0), neg=splat(minus_inf);
        for(int i=1;i<=m;++i){
            auto cut=boundary(a,i,s);
            const int* hist=a.c[i].n;
            int symbols[29],len=0;
            for(int k=0;k<=28;k++) if(hist[k]) symbols[len++]=k;
            if(!len) throw std::logic_error("empty SIMD column");
            Vec xcredit=splat(cut.credit),xlive=splat(cut.live),xopen=splat(cut.open),xmore=splat(cut.more);
            Vec diagD=i==1?zero:neg,diagH=neg,diagV=i==1?neg:splat(edge);
            edge+=a.c[i].score[i==1?TO:TE]*b.rows;
            Vec leftD=neg,leftV=i==m?neg:splat(edge),carry=neg;
            unsigned char* dst=trace.data()+size_t(i-1)*pitch;
            for(int j=0;j<pitch;j+=8){
                Vec upD=ld(D,j),upH=ld(H,j),upV=ld(V,j);
                Vec live=ld(Live,j);
                Vec d=preceding(diagD,upD);
                Vec h1=plusv(preceding(diagH,upH),mul(xcredit,live));
                Vec v1=plusv(preceding(diagV,upV),mul(xlive,ld(Credit,j)));
                diagD=upD; diagH=upH; diagV=upV;
                Vec sub=ld(symbols[0],j);
                if constexpr(!Pair){
                    sub=mul(sub,splat(hist[symbols[0]]));
                    for(int k=1;k<len;++k) sub=plusv(sub,mul(ld(symbols[k],j),splat(hist[symbols[k]])));
                }
                Vec hv=vmax(h1,v1);
                Vec valueD=plusv(vmax(d,hv),sub);
                __mmask8 dh=Pair?_mm512_cmpge_epi64_mask(h1,v1):_mm512_cmpgt_epi64_mask(h1,v1);
                Vec code=_mm512_mask_mov_epi64(splat(2),dh,splat(1));
                code=_mm512_maskz_mov_epi64(_mm512_cmpge_epi64_mask(hv,d),code);
                __mmask8 allow=Pair||i==1?0:(j==0?0xfe:0xff);
                __mmask8 crossV=allow&_mm512_cmpge_epi64_mask(upH,upD);
                Vec vo=plusv(_mm512_mask_mov_epi64(upD,crossV,upH),mul(ld(Open,j),xlive));
                Vec ve=plusv(upV,mul(ld(More,j),xlive));
                Vec valueV=vmax(vo,ve);
                Vec vc=_mm512_maskz_mov_epi64(crossV,splat(16));
                code=_mm512_or_si512(code,_mm512_mask_mov_epi64(vc,_mm512_cmpge_epi64_mask(ve,vo),splat(32)));
                Vec pd=preceding(leftD,valueD), pv=preceding(leftV,valueV);
                leftD=valueD; leftV=valueV;
                __mmask8 crossH=allow&_mm512_cmpge_epi64_mask(pv,pd);
                Vec open=plusv(_mm512_mask_mov_epi64(pd,crossH,pv),mul(xopen,live));
                Vec sum=mul(xmore,ld(Accum,j));
                Vec candidate=_mm512_sub_epi64(open,sum);
                Vec best=vmax(carry,inclusive(candidate));
                Vec prior=preceding(carry,best);
                carry=_mm512_permutexvar_epi64(splat(7),best);
                Vec hc=_mm512_maskz_mov_epi64(crossH,splat(8));
                code=_mm512_or_si512(code,_mm512_mask_mov_epi64(hc,_mm512_cmpge_epi64_mask(prior,candidate),splat(4)));
                st(D,j,valueD); st(V,j,valueV); st(H,j,plusv(best,sum));
                _mm_storel_epi64(reinterpret_cast<__m128i*>(dst+j),_mm512_cvtepi64_epi8(code));
            }
        }
        Score d=plane(D)[n-1],hh=plane(H)[n-1],v=plane(V)[n-1];
        int state=d>=std::max(hh,v)?0:hh>v?1:2;
        std::string path;
        int i=m,j=n;
        while(i && j){
            path.push_back("DHV"[state]);
            unsigned dir=trace[size_t(i-1)*pitch+j-1];
            i-=state!=1; j-=state!=2;
            state=(dir>>(2*state))&3;
        }
        path.append(i,'V'); path.append(j,'H');
        std::reverse(path.begin(),path.end());
        stats.cells+=size_t(m)*n;
        stats.steps+=path.size();
        ++stats.simd;
        stats.full=std::max<uint64_t>(stats.full,size_t(m)*n);
        stats.peak=std::max<uint64_t>(stats.peak,bytes);
        return path;
    }
};
