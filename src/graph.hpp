// SPDX-License-Identifier: GPL-3.0-only
#pragma once
namespace warp_prob {
#ifdef EXACT_CUDA
void device_consistency(int,int,int,int,const int*,const int*,const int*,double*);
inline void on_device(Grid& a,const Maps& letters,int passes){
    const int n=int(letters.size());
    vector<int> base(n+1);
    for(int i=0;i<n;i++)base[i+1]=base[i]+int(letters[i].size());
    int nodes=base[n];vector<int> offset(nodes+1);
    for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(x!=y){
        const Matrix& m=a[x*n+y];
        for(int i=0;i<m.rows;i++)
            offset[base[x]+i+1]+=m.start[i+1]-m.start[i];
    }
    std::partial_sum(offset.begin(),offset.end(),offset.begin());
    int edges=offset.back()/2;
    vector<int> endpoints(2*size_t(edges)),adj(4*size_t(edges)),ptr=offset;
    vector<double> p(edges);
    int at=0;
    for(int x=0;x<n;x++)for(int y=x+1;y<n;y++){
        auto& m=a[x*n+y];
        for(int i=0;i<m.rows;i++)for(int k=m.start[i];k<m.start[i+1];k++){
            int u=base[x]+i,v=base[y]+m.edges[k].col;
            int h=ptr[u]++,g=ptr[v]++;
            adj[2*h]=v;adj[2*h+1]=at;
            adj[2*g]=u;adj[2*g+1]=at;
            endpoints[2*at]=u;endpoints[2*at+1]=v;p[at++]=m.edges[k].p;
        }
    }
    if(at!=edges)throw std::runtime_error("invalid residue graph");
    // The GPU graph stores each edge once. Rebuild transposes on return.
    for(int x=0;x<n;x++)for(int y=x+1;y<n;y++)a[y*n+x]=Matrix{};
    device_consistency(n,nodes,edges,passes,endpoints.data(),offset.data(),adj.data(),p.data());
    vector<int>().swap(endpoints);vector<int>().swap(adj);
    at=0;
    for(int x=0;x<n;x++)for(int y=x+1;y<n;y++){
        auto& m=a[x*n+y];
        for(auto& arc:m.edges)arc.p=p[at++];
        a[y*n+x]=m.transpose();
    }
}
#endif
} // namespace warp_prob
