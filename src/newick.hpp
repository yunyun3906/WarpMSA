// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace exact {
// IDs here are sorted, unique leaf labels without the FASTA '>'.
// Reproduce v2.8.22 -gt_export on unique rows: raw full labels,
// unit branches except at the root, semicolon, no trailing newline.
inline std::string export_tree(const std::vector<std::pair<int,int>>& tree,
                               const std::vector<std::string>& names) {
    if (names.empty() || tree.size()+1!=names.size() ||
        names.size()>std::size_t(std::numeric_limits<int>::max()/2))
        throw std::invalid_argument("inconsistent tree dimensions");
    const int n=int(names.size()), root=2*n-2;
    std::string out;
    std::vector<int> pending{root};
    constexpr int comma=-1, close=-2, finish=-3;
    while (!pending.empty()) {
        int x=pending.back();
        pending.pop_back();
        if (x==comma) out+=',';
        else if (x==close) out+="):1.0";
        else if (x==finish) out+=");";
        else if (x<n) {
            out+=names[x];
            out+=(x==root?";":":1.0");
        } else {
            auto [a,b]=tree[x-n];
            if (a<0 || b<0 || a>=x || b>=x || a==b)
                throw std::invalid_argument("invalid child in tree");
            out+='(';
            pending.push_back(x==root?finish:close);
            pending.push_back(b);
            pending.push_back(comma);
            pending.push_back(a);
        }
    }
    return out;
}
} // namespace exact
