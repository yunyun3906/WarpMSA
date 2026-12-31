// SPDX-License-Identifier: GPL-3.0-only
#include "../src/accurate.hpp"
#include <iomanip>
int main(){
    warp_prob::Model model;
    std::cout<<std::setprecision(17);
    std::string x,y;
    while(std::cin>>x>>y){
        auto p=warp_prob::posterior(model,model.encode(x),model.encode(y),0);
        std::cout<<warp_prob::similarity(p);
        for(auto arc:p.edges)std::cout<<' '<<arc.p;
        std::cout<<'\n';
    }
}
