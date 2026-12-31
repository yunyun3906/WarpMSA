// SPDX-License-Identifier: GPL-3.0-only
#include "../src/accurate.hpp"
#include <iostream>
int main(){
    using namespace warp_prob;
    std::mt19937 r(212);
    double worst=0; size_t count=0;
    for(int n:{3,8,17}){
        Grid a(n*n);
        vector<int> seq(n);
        for(auto& x:seq)x=30+int(r()%127);
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            Matrix m(seq[i],seq[j]);
            for(int x=0;x<m.rows;x++){
                for(int y=0;y<m.cols;y++)if(r()%19==0)m.edges.push_back({y,(r()%800+1)/1000.0});
                m.start[x+1]=int(m.edges.size());
            }
            a[j*n+i]=m.transpose(); a[i*n+j]=std::move(m);
        }
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            auto p=relax(a,n,i,j);
            const auto& orig=a[i*n+j];
            for(int x=0;x<seq[i];x++)for(int h=orig.start[x];h<orig.start[x+1];h++){
                auto e=orig.edges[h];
                long double d=2*e.p;
                for(int z=0;z<n;z++) if(z!=i&&z!=j){
                    auto& left=a[i*n+z];auto& right=a[j*n+z];
                    for(int l=left.start[x];l<left.start[x+1];l++)
                        for(int k=right.start[e.col];k<right.start[e.col+1];k++)
                            if(left.edges[l].col==right.edges[k].col)
                                d+=static_cast<long double>(left.edges[l].p)*right.edges[k].p;
                }
                worst=std::max(worst,std::abs(p[h]-double(d/n)));++count;
            }
        }
    }
    std::cout<<"sparse support consistency checks="<<count<<" max_error="<<worst<<'\n';
    if(count<1000 || worst>2e-12)return 1;
}
