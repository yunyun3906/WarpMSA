// SPDX-License-Identifier: GPL-3.0-only
// FAMSA 2.8.22 refinement objective, evaluated with an active-interval
// sweep instead of triangular arrays. The two scores agree for valid
// complete gapped profiles in the common integer domain. See docs/ALGORITHM.md.
#include "common.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <memory>
#if defined(__AVX512BW__) || defined(__AVX2__)
#include <immintrin.h>
#endif
#include <limits>
#include <stdexcept>

namespace exact {
namespace {
constexpr unsigned char gap_byte=30;

// For N <= 1000 and W < 2^31, even 8*N*N*W terms of magnitude 2^63
// fit in a signed 128-bit sum. Check the final narrowing after cancellation.
#if defined(__SIZEOF_INT128__) && !defined(WARPMSA_PORTABLE_WIDE)
using Wide=__int128_t;
Score checked_score(Wide x) {
    if(x<std::numeric_limits<Score>::min() || x>std::numeric_limits<Score>::max())
        throw std::overflow_error("refinement score outside int64 range");
    return Score(x);
}
#else
// Two's-complement limbs for compilers without native 128-bit integers.
// Unsigned operations preserve every bit of the bounded signed result.
struct Wide {
    uint64_t lo,hi;
    Wide(Score x):lo(uint64_t(x)),hi(x<0 ? UINT64_MAX : 0) {}
    Wide(uint64_t low,uint64_t high):lo(low),hi(high) {}
    Wide& operator+=(Wide x) {
        lo+=x.lo;
        hi+=x.hi+(lo<x.lo);
        return *this;
    }
    friend Wide operator+(Wide a,Wide b) { return a+=b; }
    friend Wide operator*(Wide a,Score b) {
        const uint64_t y=uint64_t(b);
        // High half of a.lo*y via four unsigned 32-by-32 products.
        const uint64_t a0=uint32_t(a.lo),a1=a.lo>>32,b0=uint32_t(y),b1=y>>32;
        const uint64_t p=a0*b0,q=a0*b1,r=a1*b0;
        const uint64_t carry=((p>>32)+uint32_t(q)+uint32_t(r))>>32;
        const uint64_t high=a1*b1+(q>>32)+(r>>32)+carry;
        // Include the high limbs of a and the sign-extended multiplier.
        return {a.lo*y,high+a.hi*y-(b<0 ? a.lo : 0)};
    }
    friend Wide operator*(Score a,Wide b) { return b*a; }
};
Score checked_score(Wide x) {
    const Score value=std::bit_cast<Score>(x.lo);
    if(x.hi!=(value<0 ? UINT64_MAX : 0))
        throw std::overflow_error("refinement score outside int64 range");
    return value;
}
#endif

// One value per possible starting column. An active interval is present
// from its first through its last gap, inclusive. All rows that end a gap
// at the same column must see the same state before any removals.
class Starts {
    std::vector<int> sums;
public:
    explicit Starts(size_t width): sums(width+1) {}
    void change(size_t position,int count) {
        for(size_t u=position+1;u<sums.size();u+=u&-u) sums[u]+=count;
    }
    int through(size_t position) const {
        int count=0;
        for(size_t u=position+1;u;u&=u-1) count+=sums[u];
        return count;
    }
};

// Encode one contiguous tile of one row. Never read padding across the row.
inline uint64_t gap_bits(const char* data,int len) {
#if defined(__AVX512BW__)
    const __mmask64 valid=len==64?~uint64_t(0):(uint64_t(1)<<len)-1;
    const __m512i v=_mm512_maskz_loadu_epi8(valid,data);
    const uint64_t mask=_mm512_cmpeq_epi8_mask(v,_mm512_set1_epi8(gap_byte));
    if(_mm512_cmpgt_epu8_mask(v,_mm512_set1_epi8(23))!=mask)
        throw std::invalid_argument("unrecognized scoring symbol");
    return mask;
#else
    uint64_t mask=0;
    int i=0;
#if defined(__AVX2__)
    for(;i+32<=len;i+=32){
        const auto v=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(data+i));
        const auto gaps=_mm256_cmpeq_epi8(v,_mm256_set1_epi8(gap_byte));
        const auto limit=_mm256_set1_epi8(23);
        const auto residues=_mm256_cmpeq_epi8(_mm256_max_epu8(v,limit),limit);
        if(_mm256_movemask_epi8(_mm256_or_si256(gaps,residues))!=-1)
            throw std::invalid_argument("unrecognized scoring symbol");
        mask|=uint64_t(uint32_t(_mm256_movemask_epi8(gaps)))<<i;
    }
#endif
    for(;i<len;++i) {
        const unsigned char c=data[i];
        if(c==gap_byte) mask|=uint64_t(1)<<i;
        else if(c>=24) throw std::invalid_argument("unrecognized scoring symbol");
    }
    return mask;
#endif
}

// Bucket intervals by their inclusive right endpoint within a 64-column
// tile. Only one unfinished run per row can cross the tile boundary.
struct GapTile {
    int n;
    std::unique_ptr<int[]> edges;
    std::array<int,64> added,used;
    explicit GapTile(int rows):n(rows),edges(new int[size_t(n)*64]){}
    void collect(const Rows& rows,int base,int width,std::vector<int>& left) {
        const int len=std::min(64,width-base);
        added.fill(0);used.fill(0);
        for(int i=0;i<n;++i){
            const char* p=rows[i].data()+base;
            const uint64_t g=gap_bits(p,len);
            if(!g) continue;
            const bool carries=(base+len<width && p[len]==gap_byte);
            uint64_t opens=g&~((g<<1)|uint64_t(left[i]>=0));
            uint64_t ends=g&~((g>>1)|(uint64_t(carries)<<(len-1)));
            while(ends){
                const int b=std::countr_zero(ends);
                int start=left[i];
                if(start<0){
                    if(!opens) throw std::logic_error("end without a matching gap start");
                    const int a=std::countr_zero(opens);
                    ++added[a];
                    start=base+a;
                    opens&=opens-1;
                }
                if(start==0 && base+b+1==width)
                    throw std::invalid_argument("all-gap refinement row");
                edges[b*n+used[b]++]=start;
                left[i]=-1;
                ends&=ends-1;
            }
            if(opens){
                const int a=std::countr_zero(opens);
                ++added[a];
                left[i]=base+a;
            }
        }
    }
};

template<bool Tiled=false>
Score evaluate_rows(const std::vector<std::string>& rows,const Scoring& s,const Profile* p) {
    if(rows.empty() || rows[0].empty() || rows.size()>1000 ||
       rows[0].size()>=size_t(std::numeric_limits<int>::max()))
        throw std::invalid_argument("score requires 1..1000 nonempty refinement rows of supported width");
    const int n=int(rows.size()),width=int(rows.front().size());
    if(p && (p->rows!=n || p->width()!=width))
        throw std::invalid_argument("profile/row scoring dimension mismatch");
    for(const auto& row:rows)
        if(row.size()!=size_t(width)) throw std::invalid_argument("ragged scoring input");

    Starts active(width);
    std::vector<int> left(n,-1),ending(width),closing;
    closing.reserve(n);
    std::vector<Score> prefix(p ? 0 : width+1);
    GapTile tile(Tiled?n:0);
    Wide result=0;
    for(int j=0;j<width;++j) {
        int residues=0;
        std::array<int,24> counts{};
        closing.clear();
        if constexpr(Tiled){
            const int b=j&63;
            if(!b) tile.collect(rows,j,width,left);
            if(tile.added[b]) active.change(j,tile.added[b]);
            for(int k=0;k<tile.used[b];++k){
                const int l=tile.edges[b*n+k];
                if(!ending[l]++) closing.push_back(l);
            }
        } else for(int i=0;i<n;++i) {
            const auto& row=rows[i];
            const unsigned char c=row[j];
            if(c==gap_byte) {
                if(left[i]<0) {
                    left[i]=j;
                    active.change(j,1);
                }
                if(j+1==width || row[j+1]!=char(gap_byte)) {
                    const int l=left[i];
                    if(!ending[l]++) closing.push_back(l);
                    if(l==0 && j+1==width)
                        throw std::invalid_argument("all-gap refinement row");
                    left[i]=-1;
                }
            } else {
                if(c>=24) throw std::invalid_argument("unrecognized scoring symbol");
                if(!p) { ++counts[c]; ++residues; }
            }
        }
        // Refinement may reposition gaps after building the column counters.
        // Use the supplied columns for all terms except the opening correction.
        const int* cnt=p ? p->c[j+1].n : counts.data();
        if(p) {
            int inner=cnt[GO]+cnt[GE],outer=cnt[TO]+cnt[TE];
            result+=(n-inner-outer)*(Wide(inner)*s.ge+Wide(outer)*s.te);
        } else {
            if(!residues) throw std::invalid_argument("all-gap refinement column");
            prefix[j+1]=prefix[j]+residues;
        }
        // One score per unordered pair. Use the upper triangle even if
        // callers supply a non-symmetric matrix.
        for(int x=0;x<24;++x) if(cnt[x]) {
            result+=Wide(s.matrix[x][x])*(cnt[x]*(cnt[x]-1)/2);
            for(int y=x+1;y<24;++y) if(cnt[y])
                result+=Wide(s.matrix[x][y])*cnt[x]*cnt[y];
        }
        for(int l:closing) {
            const bool terminal=l==0 || j+1==width;
            const int opens=n-active.through(l);
            const Score extensions=(p ? 0 : prefix[j+1]-prefix[l])-opens;
            // An identical run in a different row is covered, never an
            // opening. For supplied profiles, replace an already charged
            // extension with an opening per exposed run.
            result+=ending[l]*(Wide(opens)*(terminal?s.to:s.go)
                          +Wide(extensions)*(terminal?s.te:s.ge));
        }
        for(int l:closing) {
            active.change(l,-ending[l]);
            ending[l]=0;
        }
    }
    return checked_score(result);
}
} // namespace

Score total_score(const std::vector<std::string>& rows,const Scoring& s) {
    return evaluate_rows(rows,s,nullptr);
}

Score total_score_profile(const std::vector<std::string>& rows,const Scoring& s,const Profile& p) {
    return evaluate_rows<true>(rows,s,&p);
}
} // namespace exact

#ifdef EXACT_SCORE_SELFTEST
#include <iostream>
#include <random>
namespace {
using namespace exact;
using Rows=std::vector<std::string>;
void test_wide_score() {
    constexpr Score low=std::numeric_limits<Score>::min();
    constexpr Score high=std::numeric_limits<Score>::max();
    constexpr Score factor=(Score(1)<<40)+713;
    if(checked_score(Wide(low))!=low || checked_score(Wide(high))!=high ||
       checked_score(Wide(low)*factor+Wide(high)*factor)!=-factor ||
       checked_score(999*(Wide(low)*(-factor)+Wide(high)*(-factor)))!=999*factor)
        throw std::runtime_error("wide arithmetic mismatch");
    for(Wide x:{Wide(high)+Wide(1),Wide(low)+Wide(-1),Wide(low)*low,Wide(high)*low}) {
        try { (void)checked_score(x); }
        catch(const std::overflow_error&) { continue; }
        throw std::runtime_error("wide narrowing overflow missed");
    }
    // Each column alone exceeds int64. Only the final score fits.
    Scoring s{};
    s.matrix[0][0]=high;
    s.matrix[1][1]=low;
    if(total_score(Rows(1000,std::string{0,1}),s)!=-499500)
        throw std::runtime_error("wide cancellation mismatch");
#if defined(__SIZEOF_INT128__) && defined(WARPMSA_PORTABLE_WIDE)
    // Cross-check both limbs, including negative products and carries.
    std::mt19937_64 gen(73191);
    auto draw=[&]{return std::bit_cast<Score>(uint64_t(gen()));};
    for(int i=0;i<8192;++i) {
        const Score a=draw()/4096,b=draw(),c=draw()/4096,d=draw(),k=draw()%1001;
        const Wide value=(Wide(a)*b+Wide(c)*d)*k;
        const auto ref=__uint128_t((__int128_t(a)*b+__int128_t(c)*d)*k);
        if(value.lo!=uint64_t(ref) || value.hi!=uint64_t(ref>>64))
            throw std::runtime_error("portable/native wide differential mismatch");
    }
    std::cout<<"portable wide integer checks passed: 8192\n";
#endif
}
// Independent pairwise oracle: scan the original ungapped-to-gapped
// transitions of each row. Charge the first opposing residue as opening.
Score slow_score(const Rows& rows,const Scoring& s) {
    auto gaps=[&](const std::string& a,const std::string& b) {
        Score value=0;
        size_t p=0;
        while(p<a.size()) {
            if(a[p]!=30) {++p;continue;}
            const size_t start=p;
            int seen=0;
            while(p<a.size() && a[p]==30) seen+=b[p++]!=30;
            if(seen) {
                const bool tail=!start || p==a.size();
                value+=(tail?s.to:s.go)+(seen-1)*(tail?s.te:s.ge);
            }
        }
        return value;
    };
    Score value=0;
    for(size_t i=0;i<rows.size();++i) for(size_t j=0;j<i;++j) {
        const auto& a=rows[i]; const auto& b=rows[j];
        value+=gaps(a,b)+gaps(b,a);
        for(size_t k=0;k<a.size();++k) if(a[k]!=30 && b[k]!=30)
            value+=s.matrix[std::min<int>(a[k],b[k])][std::max<int>(a[k],b[k])];
    }
    return value;
}
}
int main() {
    test_wide_score();
    Scoring s{};
    s.go=-31337;s.ge=-401;s.to=-1201;s.te=-23;
    for(int i=0;i<24;++i) for(int j=0;j<24;++j)
        s.matrix[i][j]=i==j?4507:91*i-47*j-1583;
    size_t checked=0;
    auto compare=[&](const Rows& rows){
        const auto truth=slow_score(rows,s);
        if(total_score(rows,s)!=truth) throw std::runtime_error("total score mismatch");
        Profile profile;
        profile.rows=int(rows.size());
        profile.c.resize(rows.front().size()+1);
        for(const auto& row:rows) {
            size_t begin=row.find_first_not_of(char(30)), end=row.find_last_not_of(char(30));
            for(size_t j=0;j<row.size();++j) {
                int code=row[j];
                if(code==30) {
                    bool terminal=j<begin || j>end, first=!j || row[j-1]!=30;
                    code=terminal?(first?TO:TE):(first?GO:GE);
                }
                ++profile.c[j+1].n[code];
            }
        }
        if(total_score_profile(rows,s,profile)!=truth) throw std::runtime_error("profile score mismatch");
        if(evaluate_rows<false>(rows,s,&profile)!=truth) throw std::runtime_error("scalar profile mismatch");
        if(profile.width()>1) {
            std::swap(profile.c[1],profile.c.back());
            if(total_score_profile(rows,s,profile)!=evaluate_rows<false>(rows,s,&profile))
                throw std::runtime_error("stale column differential");
        }
        ++checked;
    };
    // Enumerate all binary gap patterns for three nonempty rows up to
    // width 5, including one-column runs, identical and nested intervals.
    for(int w=1;w<=5;++w) {
        const int full=(1<<w)-1;
        for(int a=0;a<full;++a) for(int b=0;b<full;++b) for(int c=0;c<full;++c) {
            if(a&b&c) continue;
            Rows rows;
            for(int mask:{a,b,c}) {
                std::string line;
                for(int j=0;j<w;++j) line+=char(mask&(1<<j)?30:(mask+j)%24);
                rows.push_back(line);
            }
            compare(rows);
        }
    }
    std::mt19937 rng(282207);
    for(int test=0;test<2000;++test) {
        int n=1+rng()%16,w=1+rng()%97;
        Rows rows(n,std::string(w,char(30)));
        for(auto& x:rows) {
            for(char& y:x) if(rng()%3==0) y=char(rng()%24);
            x[rng()%w]=char(rng()%24);
        }
        for(int j=0;j<w;++j) rows[rng()%n][j]=char(rng()%24);
        compare(rows);
    }
    compare(Rows{std::string(100000,0),std::string(99999,30)+char(8),char(5)+std::string(99999,30)});
    // Before moving: A-B/CDE. After moving: AB-/CDE. The profile
    // provides an internal extension, the actual run a terminal correction.
    Profile stale;
    stale.rows=2;
    stale.c.resize(4);
    stale.c[1].n[0]=stale.c[1].n[2]=1;
    stale.c[2].n[GO]=stale.c[2].n[3]=1;
    stale.c[3].n[1]=stale.c[3].n[4]=1;
    if(total_score_profile(Rows{{0,1,30},{2,3,4}},s,stale)!=
       s.matrix[0][2]+s.matrix[1][4]+s.ge+s.to-s.te)
        throw std::runtime_error("mixed column/run score mismatch");
    ++checked;
    for(int w:{63,64,65,127,128,129,191,192,193,511,512,513}){
        for(int density:{0,1,5,50,95,99,100}){
            Rows rows(19,std::string(w,30));
            for(auto& row:rows){
                for(char& x:row) if(int(rng()%100)<density) x=char(rng()%24);
                row[rng()%w]=char(rng()%24);
            }
            rows[0].assign(w,0);
            rows[1].assign(w,30);rows[1][0]=1;
            rows[2].assign(w,30);rows[2][w-1]=2;
            for(int j=0;j<w;++j) rows[3][j]=j%2?char(30):char(7);
            compare(rows);
        }
    }
    std::cout<<"refinement score checks passed: "<<checked<<"\n";
}
#endif
