// SPDX-License-Identifier: GPL-3.0-only
// Included inside tree.cpp after Eight. The mask layout and lane order
// are shared with the AVX-512 kernel. Each pass handles two or four rows.
#pragma once

namespace panel_bits {
#if defined(__aarch64__) || defined(_M_ARM64)
using Vec = uint64x2_t;
inline Vec ones() { return vdupq_n_u64(~U64{0}); }
inline Vec load(const U64* p) { return vld1q_u64(p); }
inline void store(U64* p,Vec x) { vst1q_u64(p,x); }
inline Vec hit(Vec s,Vec m) { return vandq_u64(s,m); }
inline Vec add(Vec x,Vec y) { return vaddq_u64(x,y); }
inline Vec next(Vec s,Vec t,Vec sum) { return vorrq_u64(sum,veorq_u64(s,t)); }
inline Vec carry(Vec s,Vec t,Vec sum) {
    return vshrq_n_u64(vorrq_u64(t,vbicq_u64(s,sum)),63);
}
#elif defined(__AVX2__)
using Vec = __m256i;
inline Vec ones() { return _mm256_set1_epi64x(-1); }
inline Vec load(const U64* p) { return _mm256_load_si256(reinterpret_cast<const Vec*>(p)); }
inline void store(U64* p,Vec x) { _mm256_store_si256(reinterpret_cast<Vec*>(p),x); }
inline Vec hit(Vec s,Vec m) { return _mm256_and_si256(s,m); }
inline Vec add(Vec x,Vec y) { return _mm256_add_epi64(x,y); }
inline Vec next(Vec s,Vec t,Vec sum) { return _mm256_or_si256(sum,_mm256_xor_si256(s,t)); }
inline Vec carry(Vec s,Vec t,Vec sum) {
    return _mm256_srli_epi64(_mm256_or_si256(t,_mm256_andnot_si256(sum,s)),63);
}
#else // SSE2
using Vec = __m128i;
inline Vec ones() { return _mm_set1_epi32(-1); }
inline Vec load(const U64* p) { return _mm_load_si128(reinterpret_cast<const Vec*>(p)); }
inline void store(U64* p,Vec x) { _mm_store_si128(reinterpret_cast<Vec*>(p),x); }
inline Vec hit(Vec s,Vec m) { return _mm_and_si128(s,m); }
inline Vec add(Vec x,Vec y) { return _mm_add_epi64(x,y); }
inline Vec next(Vec s,Vec t,Vec sum) { return _mm_or_si128(sum,_mm_xor_si128(s,t)); }
inline Vec carry(Vec s,Vec t,Vec sum) {
    return _mm_srli_epi64(_mm_or_si128(t,_mm_andnot_si128(sum,s)),63);
}
#endif
} // namespace panel_bits

template<int W>
inline Eight lengths8(const Eight* masks,const std::string& query) {
    namespace bits=panel_bits;
    using V=bits::Vec;
    constexpr int lanes=sizeof(V)/sizeof(U64);
    static_assert(W>=1 && W<=16 && alignof(Eight)>=sizeof(V));
    Eight counts;
    for(int base=0;base<8;base+=lanes) {
        V state[W];
        for(auto& s:state) s=bits::ones();
        for(unsigned char c:query) {
            // Encoded symbols 0..19 have match planes. Plane 20 is empty.
            const Eight* plane=masks+W*c;
            V incoming{};
            for(int k=0;k<W;++k) {
                const V s=state[k];
                const V t=bits::hit(s,bits::load(plane[k].bits+base));
                const V sum=bits::add(bits::add(s,t),incoming);
                // t is a subset of s. The carry-out bit of s+t+incoming
                // is the high bit of t | (s & ~sum), separately per lane.
                if(k+1<W) incoming=bits::carry(s,t,sum);
                state[k]=bits::next(s,t,sum);
            }
        }
        for(const auto& s:state) {
            alignas(32) U64 row[lanes];
            bits::store(row,s);
            for(int j=0;j<lanes;++j) counts.bits[base+j]+=std::popcount(~row[j]);
        }
    }
    return counts;
}
