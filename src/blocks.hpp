// SPDX-License-Identifier: GPL-3.0-only
// Included inside namespace exact after Input and Tree.
// Posterior blocks are disjoint. Each assigned path is written exactly once.
inline void block_paths(const Input& data,const Tree& tree,vector<string>& paths,
                        int threads,bool off){
    double start=now();
    int n=int(data.upper.size());
    struct Size {int rows=0;uint64_t sum=0,cells=0;bool fits=false;};
    vector<Size> meta(2*n-1);
    for(int i=0;i<n;i++)meta[i]={1,data.upper[i].size(),0,data.upper[i].size()<=8192};
    for(int v=n;v<2*n-1;v++){
        auto [l,r]=tree[v-n];
        auto a=meta[l],b=meta[r];
        auto& x=meta[v];
        x.rows=a.rows+b.rows;
        if(x.rows>16 || !a.fits || !b.fits)continue;
        x.sum=a.sum+b.sum;
        x.cells=a.cells+b.cells+a.sum*b.sum;
        x.fits=x.cells<=4000000;
    }
    vector<int> roots,work{2*n-2};
    int covered=0;
    uint64_t cells=0;
    while(!work.empty()){
        int v=work.back();work.pop_back();
        if(v<n)continue;
        if(meta[v].fits){
            roots.push_back(v);covered+=meta[v].rows;cells+=meta[v].cells;
        }else{
            auto [l,r]=tree[v-n];work.push_back(l);work.push_back(r);
        }
    }
    parallel_jobs(std::min(threads,16),int(roots.size()),[&](int i,int){
        const int root=roots[i];
        vector<int> leaves;
        auto collect=[&](auto&& self,int v)->void{
            if(v<n){leaves.push_back(v);return;}
            auto [l,r]=tree[v-n];self(self,l);self(self,r);
        };
        collect(collect,root);
        std::sort(leaves.begin(),leaves.end());
        vector<string> seq;
        for(int v:leaves)seq.push_back(data.upper[v]);
        warp_prob::Maps pos;
        int w=warp_prob::align(seq,1,2,off?0:100,false,pos,false,false);
        // For each subtree use the sorted union of the root columns occupied
        // by its leaves. A projected child column always maps to one parent
        // column, so composition exactly recovers the block alignment.
        auto project=[&](auto&& self,int v)->vector<int>{
            if(v<n){
                size_t j=std::lower_bound(leaves.begin(),leaves.end(),v)-leaves.begin();
                return std::move(pos[j]);
            }
            auto [l,r]=tree[v-n];
            auto a=self(self,l),b=self(self,r);
            size_t x=0,y=0;
            vector<int> occupied;
            string& trace=paths[v-n];
            while(x<a.size()||y<b.size()){
                int u=x<a.size()?a[x]:w,t=y<b.size()?b[y]:w;
                occupied.push_back(std::min(u,t));
                trace.push_back(u==t?'D':u<t?'V':'H');
                x+=u<=t;y+=t<=u;
            }
            return occupied;
        };
        auto columns=project(project,root);
        require(int(columns.size())==w,"block has an empty column");
    });
    cerr<<"mode=blocks blocks="<<roots.size()<<" covered="<<covered<<" distinct="<<n
        <<" block_cells="<<cells<<" block_s="<<now()-start<<'\n';
}
