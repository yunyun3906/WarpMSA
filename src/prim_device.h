// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <cstdint>
#include <vector>
#include <string>
namespace exacttree {
using Key = unsigned long long;
using Word = unsigned int;
constexpr int idmask=(1<<22)-1;
constexpr int maxlen=2304;
#ifdef __CUDACC__
#define TRI_HOST_DEVICE __host__ __device__
#else
#define TRI_HOST_DEVICE
#endif
struct PairNumber {int a,b; unsigned r;};
TRI_HOST_DEVICE inline Key pairs_of(int n) { return (Key(n)*Key(n-1))>>1; }
TRI_HOST_DEVICE inline Key encode(unsigned r,int u,int v,int n) {
    const int a=u<v?u:v,b=u<v?v:u;
    return Key(r)*pairs_of(n) + pairs_of(n-1-a) + Key(n-b);
}
TRI_HOST_DEVICE inline PairNumber decode(Key key,int n) {
    // Invert the triangular index using only exact integer arithmetic.
    const Key span=pairs_of(n);
    const Key rank=(key-1)/span;
    const Key offset=(key-1)-rank*span;
    int lo=1,hi=n;
    while(lo+1<hi){
        int mid=(lo+hi)>>1;
        if(pairs_of(mid)<=offset)lo=mid;else hi=mid;
    }
    return {n-1-lo,n-1-int(offset-pairs_of(lo)),unsigned(rank)};
}

// The fixed key reserves zero and all ones. Both codecs order *all* edges
// identically, irrespective of physical storage and of the discovery order.
constexpr int top21=(1<<21)-1;
TRI_HOST_DEVICE inline Key packkey(unsigned r,int u,int v,int n,bool tri) {
    if(tri)return encode(r,u,v,n);
    int i=u<v?u:v, j=u<v?v:u;
    return (Key(r)<<42)|(Key(top21-i)<<21)|Key(top21-j);
}
TRI_HOST_DEVICE inline PairNumber unpackkey(Key k,int n,bool tri) {
    if(tri)return decode(k,n);
    return {top21-int((k>>21)&top21),top21-int(k&top21),unsigned(k>>42)};
}
#undef TRI_HOST_DEVICE
struct Input {
    int n, max_length, pitch, rd;
    std::vector<Word> lens, cols, ranks, slab, hist, maskoffset;
    bool tri=false;
    std::vector<double> values;
};
struct Run {
    std::vector<Key> edges;
    size_t bytes=0;
    std::string device, engine;
    double gpu_ms=0;
    int iterations=0;
};
void solve(const Input&, Run&);
}
