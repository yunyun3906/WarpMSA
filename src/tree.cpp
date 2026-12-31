// SPDX-License-Identifier: GPL-3.0-only
// Independent guide-tree builder. Semantics target FAMSA v2.8.22
// default single-linkage. See docs/ALGORITHM.md and NOTICE.md.
#include "tree.hpp"
#ifdef EXACT_CUDA
#include "prim_device.h"
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string_view>
#include "parallel.hpp"
#include "isa.hpp"
#if defined(WARPMSA_PANEL)
#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#else
#include <immintrin.h>
#endif
#endif

namespace exact {
namespace {
using Rows = std::vector<std::string>;
using Tree = std::vector<std::pair<int,int>>;
using U64 = std::uint64_t;
constexpr auto codes = [] {
    std::array<unsigned char,256> map{};
    map.fill(255);
    constexpr std::string_view abc="ARNDCQEGHILKMFPSTWYVBZX*";
    for (unsigned i=0;i<abc.size();i++) map[static_cast<unsigned>(abc[i])]=i;
    return map;
}();
inline unsigned code(unsigned char x) { return codes[x]; }
void check(bool ok, const char *why) { if (!ok) throw std::runtime_error(why); }

struct Metric {
    std::vector<double> p;
    explicit Metric(int m):p(2*m+1) {
        for (int i=0;i<=2*m;i++) p[i]=std::pow(double(i),0.75);
    }
    double operator()(int sum, int lcs) const {
        return lcs ? p[sum-2*lcs]/double(lcs)
                   : std::nextafter(std::numeric_limits<double>::max(),0.);
    }
};

struct Edge {
    double d=std::numeric_limits<double>::max();
    int a=-1, b=-1;
    // Minimum d, then greatest lexicographic *unordered* pair.
    bool operator<(const Edge &y) const {
        if (d!=y.d) return d<y.d;
        if (a!=y.a) return a>y.a;
        return b>y.b;
    }
};
using Path = std::vector<Edge>;

// One pivot against many strings. The derivative of a row of LCS
// scores is a bit set. The multiword subtraction propagates a borrow
// even if the current limbs are equal (incl. all-ones hit words).
struct Mask {
    int width=0;
    std::vector<U64> table;
    void reset(const std::string &x) {
        width=(int(x.size())+63)/64;
        table.assign(size_t(24)*width,0);
        for (int i=0;i<int(x.size());i++) {
            unsigned c=code(x[i]);
            if (c<20) table[size_t(c)*width+i/64]|=U64(1)<<(i%64);
        }
    }
    int length(const std::string &y, U64 *state) const {
        if (width==1) {
            U64 s=0;
            for (auto c:y) {
                U64 combined=s | table[code(c)];
                s=combined & ~(combined-((s<<1)|1));
            }
            return std::popcount(s);
        }
        std::fill_n(state,width,U64(0));
        for (auto c:y) {
            const auto *base=table.data()+size_t(code(c))*width;
            U64 carry=1, borrow=0;
            for (int i=0;i<width;i++) {
                U64 s=state[i], u=s|base[i], v=(s<<1)|carry;
                carry=s>>63;
                U64 diff=u-v-borrow;
                borrow=(u<v) | ((u==v) & borrow);
                state[i]=u & ~diff;
            }
        }
        int score=0;
        for (int i=0;i<width;i++) score+=std::popcount(state[i]);
        return score;
    }
};

struct alignas(64) Slot { Edge edge; };
Path cpu_path(const Rows &seqs, const Metric &metric, int threads) {
    const int n=int(seqs.size());
    Path path;
    path.reserve(n-1);
    std::vector<Edge> best(n);
    std::vector<unsigned char> seen(n,0);
    std::vector<Slot> slots(threads);
    int q=0;
    seen[q]=1;
    Mask pivot;
    pivot.reset(seqs[q]);
    const int max_words=(int(metric.p.size()/2)+63)/64;
    std::vector<U64> scratch(size_t(threads)*max_words);
    // The longest sequence is first. Reserve every word before the first
    // barrier so the shared mask never allocates during the parallel scan.
    pivot.table.reserve(size_t(max_words)*24);
    run_team(threads,[&](int tid,int team,auto sync){
        auto *buf=scratch.data()+size_t(max_words)*tid;
        for (int step=1;step<n;step++) {
            Edge winner{};
            int size=int(seqs[q].size());
            for (int base=1+tid*64;base<n;base+=team*64)
            for (int i=base;i<std::min(base+64,n);i++) {
                if (seen[i]) continue;
                int len=int(seqs[i].size());
                // Monotone distance at the maximum possible LCS.
                Edge trial{metric(size+len,std::min(size,len)),std::min(i,q),std::max(i,q)};
                if (trial<best[i]) {
                    trial.d=metric(size+len,pivot.length(seqs[i],buf));
                    if (trial<best[i]) best[i]=trial;
                }
                if (best[i]<winner) winner=best[i];
            }
            slots[tid].edge=winner;
            sync();
            if (!tid) {
                Edge next{};
                for (int i=0;i<team;i++)
                    if (slots[i].edge<next) next=slots[i].edge;
                q=seen[next.a]?next.b:next.a;
                seen[q]=1;
                path.push_back(next);
                if (step+1<n) pivot.reset(seqs[q]);
            }
            sync();
        }
    });
    return path;
}

#ifdef WARPMSA_PANEL
// E2: transpose masks once, then broadcast a query residue to eight
// adjacent (length-sorted) targets. Unknown symbols share a zero plane.
struct alignas(64) Eight { U64 bits[8]{}; };
struct alignas(64) Panel {
    int width=0, live=0;
    size_t offset=0;
    Edge best[8];
};
struct alignas(64) Pick { Edge edge; int target=-1; };

#if defined(__AVX512F__)
// s is the complement of the 0/1 derivative of the LCS score row.
// t = s & hits; s' = (s+t) | (s^t). Propagate addition carries
// between limbs, never between targets. With t a subset of s, carry
// out is the top bit of s & (t | ~sum), including incoming carry.
template<int W>
inline Eight lengths8(const Eight* masks,const std::string& query) {
    __m512i state[W];
    for(int k=0;k<W;++k) state[k]=_mm512_set1_epi64(-1);
    for(unsigned char c:query) {
        const Eight* hit=masks+W*c;
        __m512i carry=_mm512_setzero_si512();
        for(int k=0;k<W;++k) {
            const auto s=state[k];
            const auto t=_mm512_and_si512(s,_mm512_load_si512(hit+k));
            const auto sum=_mm512_add_epi64(_mm512_add_epi64(s,t),carry);
            if(k+1<W) {
                const auto bits=_mm512_ternarylogic_epi64(s,t,sum,0xd0);
                carry=_mm512_maskz_srli_epi64(0xff,bits,63);
            }
            state[k]=_mm512_ternarylogic_epi64(sum,s,t,0xf6);
        }
    }
    Eight counts;
#ifdef __AVX512VPOPCNTDQ__
    auto acc=_mm512_setzero_si512();
    for(int k=0;k<W;++k) {
        const auto d=_mm512_xor_si512(state[k],_mm512_set1_epi64(-1));
        acc=_mm512_add_epi64(acc,_mm512_popcnt_epi64(d));
    }
    _mm512_store_si512(&counts,acc);
#else
    for(int k=0;k<W;++k) {
        Eight row;
        _mm512_store_si512(&row,state[k]);
        for(int j=0;j<8;++j) counts.bits[j]+=std::popcount(~row.bits[j]);
    }
#endif
    return counts;
}

#else
#include "panel_lcs.hpp"
#endif
using Count8=Eight(*)(const Eight*,const std::string&);
constexpr Count8 kernels8[]={
    nullptr,lengths8<1>,lengths8<2>,lengths8<3>,lengths8<4>,
    lengths8<5>,lengths8<6>,lengths8<7>,lengths8<8>,
    lengths8<9>,lengths8<10>,lengths8<11>,lengths8<12>,
    lengths8<13>,lengths8<14>,lengths8<15>,lengths8<16>
};

Path panel_path(const Rows& rows,const Metric& metric,int threads) {
    const int n=int(rows.size()), groups=(n-1+7)/8;
    std::vector<Panel> panel(groups);
    Rows coded=rows;
    for(auto& row:coded)
        for(char& c:row) c=char(std::min(code(c),20u));
    size_t count=0;
    for(int g=0;g<groups;++g) {
        Panel& p=panel[g];
        p.offset=count;
        for(int j=0;j<8 && 1+8*g+j<n;++j) {
            p.live|=1<<j;
            p.width=std::max(p.width,(int(rows[1+8*g+j].size())+63)/64);
        }
        count+=21*p.width;
    }
    std::vector<Eight> masks(count);
    for(int i=1;i<n;++i) {
        const auto& p=panel[(i-1)/8];
        for(int k=0;k<int(coded[i].size());++k) {
            unsigned char c=coded[i][k];
            if(c<20) masks[p.offset+c*p.width+k/64].bits[(i-1)%8]|=U64(1)<<(k%64);
        }
    }
    std::vector<Pick> slots(2*threads);
    Path path(n-1);
    run_team(threads,[&](int tid,int team,auto sync){
        int q=0;
        for(int step=0;step<n-1;++step) {
            Pick best{};
            const auto& pivot=coded[q];
            const int size=int(pivot.size());
            if(q && ((q-1)/8)%team==tid)
                panel[(q-1)/8].live &= ~(1<<((q-1)%8));
            // Same owner for each panel throughout the whole Prim scan.
            for(int g=tid;g<groups;g+=team) {
                auto& p=panel[g];
                int active=p.live, needs=0;
                for(int flags=active;flags;flags&=flags-1) {
                    int j=std::countr_zero(unsigned(flags)), i=1+g*8+j;
                    int len=int(coded[i].size());
                    Edge lower{metric(size+len,std::min(size,len)),std::min(i,q),std::max(i,q)};
                    if(lower<p.best[j]) needs|=1<<j;
                }
                if(needs) {
                    const auto lcs=kernels8[p.width](masks.data()+p.offset,pivot);
                    for(int flags=needs;flags;flags&=flags-1) {
                        int j=std::countr_zero(unsigned(flags)), i=1+g*8+j;
                        Edge e{metric(size+int(coded[i].size()),int(lcs.bits[j])),std::min(i,q),std::max(i,q)};
                        if(e<p.best[j]) p.best[j]=e;
                    }
                }
                for(int flags=active;flags;flags&=flags-1) {
                    int j=std::countr_zero(unsigned(flags));
                    if(p.best[j]<best.edge) best={p.best[j],1+g*8+j};
                }
            }
            // Double buffering means nobody reuses this slot before
            // every reader crosses the next barrier. Only one barrier
            // per cut; each worker independently selects the same edge.
            Pick* current=slots.data()+(step&1)*threads;
            current[tid]=best;
            sync();
            for(int t=0;t<team;++t)
                if(current[t].edge<best.edge) best=current[t];
            q=best.target;
            if(!tid) path[step]=best.edge;
        }
    });
    std::fprintf(stderr,"CPU_TREE lcs=" WARPMSA_PANEL " mask_bytes=%zu panels=%d\n",masks.size()*sizeof(Eight),groups);
    return path;
}
#endif

// For any interval of Prim discovery order, the last edge to merge
// is its maximum under the same ordering used for the minimum cut.
// Build the max Cartesian tree over n-1 distinct keys by a monotone
// stack, then number internal nodes in descending breadth-first order.
// This needs O(n) work and memory, no recursion or range-query table.
Tree branches(const Path &p) {
    const int count=int(p.size()), n=count+1;
    if (!count) return {};
    std::vector<int> leaf(n,0), right_spine;
    std::vector<unsigned char> discovered(n,0);
    discovered[0]=1;
    Tree links(count,{-1,-1});
    for (int i=0;i<count;i++) {
        auto [d,a,b]=p[i];
        check(a>=0 && a<b && b<n && discovered[a]!=discovered[b] && std::isfinite(d),
              "invalid Prim cut edge");
        leaf[i+1]=discovered[a]?b:a;
        discovered[leaf[i+1]]=1;
        int previous=-1;
        while (!right_spine.empty() && p[right_spine.back()]<p[i]) {
            previous=right_spine.back();
            right_spine.pop_back();
        }
        if (!right_spine.empty()) links[right_spine.back()].second=i;
        links[i].first=previous;
        right_spine.push_back(i);
    }
    right_spine.resize(1); // root, reuse storage for breadth-first scan
    auto enqueue=[&](int child, int fallback) {
        if (child<0) return fallback;
        right_spine.push_back(child);
        return 2*n-1-int(right_spine.size());
    };
    Tree out(count);
    for (int i=0;i<count;i++) {
        int x=right_spine[i];
        int l=enqueue(links[x].first,leaf[x]);
        int r=enqueue(links[x].second,leaf[x+1]);
        out[count-1-i]={l,r};
    }
    return out;
}

#ifdef EXACT_CUDA
// Reuse the project's v7.1 packed GPU Prim backend without any upstream
// sequence or tree objects. Only feasible (length sum, LCS) pairs have
// a rank. Equal *double* distances must have the very same rank.
Path cuda_path(const Rows &seqs,const Metric &metric,int threads) {
    using namespace exacttree;
    check(seqs.size()<=idmask,"GPU vertex limit");
    Input in{};
    in.n=int(seqs.size());
    in.pitch=(in.n+31)&~31;
    in.max_length=int(metric.p.size()/2);
    const int m=in.max_length;
    check(m<=maxlen,"GPU length limit");
    std::vector<int> freq(m+1,0), upper(2*m+1,-1);
    in.rd=m+1;
    for (auto &s:seqs) { in.lens.push_back(Word(s.size())); freq[s.size()]++; }
    for (int a=1;a<=m;a++) if (freq[a])
        for (int b=a;b<=m;b++) if (freq[b]>(a==b))
            upper[a+b]=a;
    {
        std::vector<std::pair<double,unsigned>> order;
        for (int sum=2;sum<=2*m;sum++)
            for (int l=0;l<=upper[sum];l++)
                order.emplace_back(metric(sum,l),unsigned(sum*in.rd+l));
        std::sort(order.begin(),order.end());
        in.ranks.assign(size_t(2*m+1)*in.rd,~0u);
        for (const auto &[d,k]:order) {
            if (in.values.empty() || in.values.back()!=d) in.values.push_back(d);
            in.ranks[k]=unsigned(in.values.size()-1);
        }
    }
    in.tri=in.n>top21 || in.values.size()>=(1u<<22) || std::getenv("EXACT_V2_TRI");
    check(!in.values.empty() && in.values.size()<=(~Key(0)-1)/pairs_of(in.n),
          "GPU key capacity");
    // After a stable compaction sequence i can move to any slot j<=i.
    // Per-block capacity is the maximum over the whole corresponding suffix.
    const int nb=(in.n+127)/128;
    in.slab.assign(nb+1,0);
    Word high=0;
    for (int i=in.n-1;i>=0;i--) {
        high=std::max(high,in.lens[i]);
        if (!(i&127)) in.slab[i/128]=128*((high+3)/4);
    }
    size_t words=0;
    for (auto &v:in.slab) {
        auto step=v;
        v=Word(words);
        words+=step;
        check(words<2100000000ull,"GPU column index capacity");
    }
    in.cols.resize(words,0x16161616u);
    in.maskoffset.push_back(0);
    U64 mask_size=0;
    for (int i=0;i<in.n;i++) {
        mask_size+=24*((in.lens[i]+31)/32);
        if (mask_size>std::numeric_limits<Word>::max()) {
            in.maskoffset.clear();
            break;
        }
        in.maskoffset.push_back(Word(mask_size));
    }
    for (int i=0;i<in.n;i++) {
        auto &row=seqs[i];
        Word base=in.slab[i/128]+(i&127);
        for (Word j=0;j<row.size();j+=4) {
            Word value=0;
            for (Word k=0;k<4;k++)
                value|=(j+k<row.size()?code(row[j+k]):22u)<<(8*k);
            in.cols[base+128*(j/4)]=value;
        }
    }
    Run run;
    solve(in,run);
    check(run.edges.size()+1==seqs.size(),"invalid GPU edge count");
    Path path;
    path.reserve(run.edges.size());
    for (auto k:run.edges) {
        auto [a,b,r]=unpackkey(k,in.n,in.tri);
        check(a>=0 && a<b && b<in.n && r<in.values.size() && k==packkey(r,a,b,in.n,in.tri),
              "invalid GPU edge encoding");
        path.push_back({in.values[r],a,b});
    }
    // Verify all selected distances with the independent CPU recurrence.
    // This does not certify the unselected cuts; separate oracle tests do.
    std::atomic<int> failures{0};
    int nt=std::min(threads,(in.n+1023)/1024);
    run_team(nt,[&](int id,int workers,auto){
        Mask x;
        std::vector<U64> state((m+63)/64);
        for (int i=id;i<in.n-1;i+=workers) {
            auto [d,a,b]=path[i];
            if (in.lens[a]>in.lens[b]) std::swap(a,b);
            x.reset(seqs[a]);
            int l=x.length(seqs[b],state.data());
            if(metric(int(in.lens[a]+in.lens[b]),l)!=d) ++failures;
        }
    });
    check(!failures,"CPU distance audit of GPU edges failed");
    std::fprintf(stderr,"EXACT_TREE engine=%s n=%d maxlen=%d rankcount=%zu alloc=%zu kernel_ms=%.3f iters=%d audited=%zu device=%s\n",
                 run.engine.c_str(),in.n,m,in.values.size(),run.bytes,run.gpu_ms,
                 run.iterations,path.size(),run.device.c_str());
    return path;
}
#endif
} // internal

Tree build_tree(const Rows &seqs,int threads,bool gpu) {
    check(!seqs.empty() && seqs.size()<=size_t(std::numeric_limits<int>::max()/2),
          "tree requires 1..INT_MAX/2 leaves");
    check(threads>0,"positive thread count required");
    int m=0;
    for (const auto &s:seqs) {
        check(!s.empty() && s.size()<=size_t(std::numeric_limits<int>::max()/2),
              "invalid sequence length");
        m=std::max(m,int(s.size()));
        for (char c:s) check(code(c)<24,"unsupported tree symbol");
        for (size_t k=64;k+64<s.size();k+=64)
            if (code(s[k])<20 && std::all_of(s.data()+k+1,s.data()+k+64,
                    [x=s[k]](char c){return c==x;}))
                throw std::runtime_error("interior homogeneous 64-symbol word: reference carry ambiguity");
    }
    if (seqs.size()==1) return {};
    const Metric metric(m);
    Path p;
    if (gpu) {
#ifdef EXACT_CUDA
        p=cuda_path(seqs,metric,threads);
#else
        throw std::runtime_error("tree built without CUDA");
#endif
    } else {
        const int workers=std::min(threads,1+(int(seqs.size())-1)/128);
#ifdef WARPMSA_PANEL
        const char* force=std::getenv("EXACT_SCALAR_LCS");
        // Charge actual mask storage, not the longest row times every row.
        // One transposed panel has 21 planes of the longest lane's word count.
        // The cap applies only to CPU masks; it does not alter GPU routing.
        constexpr size_t budget=size_t(1024)<<20;
        size_t bound=0;
        for(size_t i=1;i<seqs.size() && bound<=budget;i+=8){
            size_t longest=0;
            for(size_t j=i;j<std::min(i+8,seqs.size());++j)
                longest=std::max(longest,seqs[j].size());
            bound+=21*((longest+63)/64)*sizeof(Eight);
        }
        if((!force || std::string_view(force)!="1") && seqs.size()>=9 &&
           m<=1024 && bound<=budget) {
            p=panel_path(seqs,metric,workers);
        } else
#endif
        {
            std::fprintf(stderr,"CPU_TREE lcs=scalar\n");
            p=cpu_path(seqs,metric,workers);
        }
    }
    check(p.size()+1==seqs.size(),"wrong edge count");
    return branches(p);
}
} // namespace exact
