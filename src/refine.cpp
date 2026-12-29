// SPDX-License-Identifier: GPL-3.0-only
// E3 deterministic two-way refinement for ordinary protein MSAs.
// Algorithm and exact comparison target: FAMSA v2.8.22 (see NOTICE.md).
#include "common.hpp"
#include <algorithm>
#include <numeric>
#include <random>
#include <set>
#include <iostream>
#include <stdexcept>
namespace exact {
namespace {
constexpr char gap=30;
using Flags=std::string;
using Index=std::vector<int>;
void demand(bool ok,const char *message){if(!ok)throw std::logic_error(message);}
#include "partition.hpp"
Index choices(const Rows& current){
    const int n=int(current.size()), width=int(current[0].size());
    Index freq(width);
    for(auto& x:current)
        for(int j=0;j<width;++j) freq[j]+=x[j]==gap;
    std::vector<std::pair<int,int>> rank;
    for(int j=0;j<width;++j) if(freq[j] && freq[j]<n)
        rank.emplace_back(std::min(freq[j],n-freq[j]),j);
    std::sort(rank.begin(),rank.end());
    Index result;
    for(auto [count,j]:rank) result.push_back(j);
    return result;
}
}
void refine(std::vector<Index>& positions,int& width,const Rows& encoded,
            const Rows& names,const Index& repr,const Scoring& s,int threads,size_t limit){
    int n=int(repr.size());
    Index order(n);
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](int a,int b){return names[repr[a]]<names[repr[b]];});
    Rows current;
    for(int i:order){
        int r=repr[i];
        if(!current.empty() && names[r]==names[repr[order[current.size()-1]]])
            throw std::invalid_argument("refinement requires unique FASTA labels among distinct rows");
        std::string row(width,gap);
        for(size_t j=0;j<positions[i].size();++j)
            row.at(positions[i][j])=encoded[r].at(j);
        current.push_back(std::move(row));
    }
    // Cache sparse coordinates until an edit is accepted. Rejecting a
    // proposal leaves all positions valid, irrespective of how it was split.
    std::vector<Index> coords(n);
    for(int i=0;i<n;++i)coords[i]=positions[order[i]];
    Score score=total_score(current,s),initial=score;
    std::mt19937 gen(5489);
    std::set<Flags> seen;
    Index splits=choices(current);
    int attempts=0,evaluated=0,changed=0,guided=0;
    for(;attempts<2000 && evaluated<100;++attempts){
        Flags side(n,0);
        if(splits.empty()){
            for(char& v:side) v=char(gen()%2);
            if(side.find_first_not_of(side.front())==std::string::npos) side[gen()%n]^=1;
        }else{
            int col=splits[gen()%splits.size()];
            bool first=current.front()[col]==gap;
            for(int i=0;i<n;++i) side[i]=((current[i][col]==gap)==first);
        }
        if(!seen.insert(side).second) continue;
        ++evaluated;
        Part a,b;
        for(int i=0;i<n;++i) (side[i]?a:b).indices.push_back(i);
        a.prepare(current,coords,s);
        b.prepare(current,coords,s);
        if((b.p.rows==1 && a.p.rows>1) || (a.p.rows>1 && b.p.rows>1 &&
           a.p.nz*b.p.width()>=b.p.nz*a.p.width())) std::swap(a,b);
        // The reference passes original column mappings to the serial
        // profile DP only. Above the parallel cutoff it uses full DP.
        int maxw=std::max(a.p.width(),b.p.width());
        bool serial=threads==1 || maxw<256;
        TraceStats stat;
        std::string path;
        if(serial && b.p.rows>1 && maxw>50){
            path=guided_path(a.p,b.p,s,a.mapping,b.mapping);
            ++guided;
        }else path=align_path(a.p,b.p,s,limit,stat);
        const bool leftSame=a.plan(path,'H'),rightSame=b.plan(path,'V');
        if(leftSame && rightSame && path.size()==current.front().size())continue;
        Rows proposal(n);
        a.apply(path.size(),proposal); b.apply(path.size(),proposal);
        if(proposal==current) continue;
        Profile combined=combine(a.p,b.p,path,s);
        Score candidate=total_score_profile(proposal,s,combined);
        if(candidate>=score){
            ++changed; score=candidate;
            current.swap(proposal);
            for(int i=0;i<n;++i){
                auto& pos=coords[i];pos.clear();
                for(int j=0;j<int(current[i].size());++j)
                    if(current[i][j]!=gap)pos.push_back(j);
            }
            seen.clear(); seen.insert(side);
            splits=choices(current);
        }
    }
    width=int(current[0].size());
    for(int i=0;i<n;++i){
        int leaf=order[i];
        Index& pos=positions[leaf];
        pos.clear();
        const auto& source=encoded[repr[leaf]];
        for(int j=0;j<width;++j) if(current[i][j]!=gap){
            demand(source.at(pos.size())==current[i][j],"refinement changed a residue");
            pos.push_back(j);
        }
        demand(pos.size()==source.size(),"refinement lost a residue");
    }
    std::cerr<<"refine_attempts="<<attempts<<" proposals="<<evaluated<<" accepted="<<changed
             <<" guided="<<guided<<" initial_score="<<initial<<" final_score="<<score<<'\n';
}
} // namespace exact
