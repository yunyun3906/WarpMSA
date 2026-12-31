// SPDX-License-Identifier: GPL-3.0-only
// Four signed 64-bit lanes, no score narrowing. The product keeps the
// bottom 64 bits including both cross terms. See the score range guard.
using Vec=__m256i;
inline Vec splat(Score x){return _mm256_set1_epi64x(x);}
inline Vec select4(Vec x,Vec mask,Vec y){return _mm256_blendv_epi8(x,y,mask);}
inline Vec ge(Vec x,Vec y){return _mm256_xor_si256(splat(-1),_mm256_cmpgt_epi64(y,x));}
inline Vec vmax(Vec x,Vec y){return select4(y,_mm256_cmpgt_epi64(x,y),x);}
inline Vec plusv(Vec x,Vec y){return _mm256_add_epi64(x,y);}
inline Vec mul(Vec x,Vec y){
    Vec a=_mm256_mul_epu32(x,y);
    Vec b=_mm256_mul_epu32(_mm256_srli_epi64(x,32),y);
    Vec c=_mm256_mul_epu32(_mm256_srli_epi64(y,32),x);
    return plusv(a,_mm256_slli_epi64(plusv(b,c),32));
}
inline Vec preceding(Vec left,Vec v){
    Vec link=_mm256_permute2x128_si256(left,v,0x21);
    return _mm256_alignr_epi8(v,link,8);
}
inline Vec inclusive(Vec v){
    v=vmax(v,_mm256_permute4x64_epi64(v,_MM_SHUFFLE(2,1,0,0)));
    return vmax(v,_mm256_permute4x64_epi64(v,_MM_SHUFFLE(1,0,0,0)));
}
struct VectorRows {
    // Recycle the column transpose within a worker, keeping each row contiguous.
    std::vector<Score> scratch;
    std::vector<unsigned char> trace;
    template<bool Pair>
    std::string run(const Profile& a,const Profile& b,const Scoring& s,TraceStats& stats){
        int m=a.width(),n=b.width(), pitch=(n+3)&~3;
        size_t bytes=size_t(pitch)*m;
        trace.resize(bytes);
        scratch.resize(size_t(37)*pitch);
        Score* p=scratch.data();
        auto plane=[&](int k){return p+size_t(k)*pitch;};
        auto ld=[&](int k,int j){return _mm256_loadu_si256(reinterpret_cast<const Vec*>(plane(k)+j));};
        auto st=[&](int k,int j,Vec v){_mm256_storeu_si256(reinterpret_cast<Vec*>(plane(k)+j),v);};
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
            for(int j=0;j<pitch;j+=4){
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
                Vec dh=Pair?ge(h1,v1):_mm256_cmpgt_epi64(h1,v1);
                Vec code=select4(splat(2),dh,splat(1));
                code=_mm256_and_si256(ge(hv,d),code);
                Vec allow=Pair||i==1?zero:(j==0?_mm256_set_epi64x(-1,-1,-1,0):splat(-1));
                Vec crossV=_mm256_and_si256(allow,ge(upH,upD));
                Vec vo=plusv(select4(upD,crossV,upH),mul(ld(Open,j),xlive));
                Vec ve=plusv(upV,mul(ld(More,j),xlive));
                Vec valueV=vmax(vo,ve);
                Vec vc=_mm256_and_si256(crossV,splat(16));
                code=_mm256_or_si256(code,select4(vc,ge(ve,vo),splat(32)));
                Vec pd=preceding(leftD,valueD), pv=preceding(leftV,valueV);
                leftD=valueD; leftV=valueV;
                Vec crossH=_mm256_and_si256(allow,ge(pv,pd));
                Vec open=plusv(select4(pd,crossH,pv),mul(xopen,live));
                Vec sum=mul(xmore,ld(Accum,j));
                Vec candidate=_mm256_sub_epi64(open,sum);
                Vec best=vmax(carry,inclusive(candidate));
                Vec prior=preceding(carry,best);
                carry=_mm256_permute4x64_epi64(best,255);
                Vec hc=_mm256_and_si256(crossH,splat(8));
                code=_mm256_or_si256(code,select4(hc,ge(prior,candidate),splat(4)));
                st(D,j,valueD); st(V,j,valueV); st(H,j,plusv(best,sum));
                Vec compact=_mm256_shuffle_epi8(code,_mm256_set_epi64x(-1,0x0800,-1,0x0800));
                auto lo=_mm256_castsi256_si128(compact),hi=_mm256_extracti128_si256(compact,1);
                _mm_storeu_si32(dst+j,_mm_unpacklo_epi16(lo,hi));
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
