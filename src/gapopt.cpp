// SPDX-License-Identifier: GPL-3.0-only
#include "common.hpp"
#include <algorithm>
#include <bit>
#include <stdexcept>
namespace exact {
// Column j contains one bit per row with a residue there. Candidate blocks
// must have disjoint residue sets. Count changes of openings via popcounts.
// After an exchange subsequent tests refer only to its untouched left flank.
bool optimize_gaps(Rows& rows,const std::vector<uint64_t>& mask) {
    if(rows.size()<2) return false;
    const int w=int(rows.front().size());
    const size_t pitch=(rows.size()+63)/64;
    if(mask.size()!=size_t(w)*pitch) throw std::logic_error("gap mask shape");
    auto col=[&](int i){return mask.data()+size_t(i)*pitch;};
    auto overlaps=[&](int a,int b){
        const auto x=col(a),y=col(b);
        for(size_t k=0;k<pitch;++k) if(x[k]&y[k]) return true;
        return false;
    };
    int ceiling=w;
    bool changed=false;
    for(int c=w-2;c>=3;--c){
        if(c+2>ceiling || overlaps(c-1,c)) continue;
        int l=c-1,h=c+1;
        while(l>1 && !overlaps(l-1,c)) --l;
        if(l<=1) continue;
        while(h+1<ceiling && !overlaps(c-1,h)) ++h;
        if(h+1>=w) continue;
        int delta=0;
        bool legal=true;
        for(size_t k=0;k<pitch;++k){
            const uint64_t a=col(c-1)[k], b=col(c)[k];
            uint64_t left=a,right=b;
            for(int j=l;j<c-1;++j) left|=col(j)[k];
            for(int j=c+1;j<h;++j) right|=col(j)[k];
            if(left&right){legal=false;break;}
            const uint64_t before=col(l-1)[k],after=col(h)[k];
            delta+=std::popcount(left&before)+std::popcount(right&after)
                  -std::popcount(a&after)-std::popcount(b&before);
        }
        if(legal && delta<0){
            for(auto& row:rows)std::rotate(row.begin()+l,row.begin()+c,row.begin()+h);
            ceiling=l;
            changed=true;
        }
    }
    return changed;
}
}
