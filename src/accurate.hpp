// SPDX-License-Identifier: GPL-3.0-only
// CPU probabilistic alignment. See docs/ACCURATE.md.
#pragma once
#include "posterior.hpp"
#include "parallel.hpp"
#include <random>
#include <utility>
#include <numeric>
#include <iostream>
#include <chrono>
namespace warp_prob {
using std::pair;
using Pair=pair<int,int>;
using Grid=vector<Matrix>;
using Maps=vector<vector<int>>;
}
#include "graph.hpp"
namespace warp_prob {
struct Peak { double score=0; int index=-1; };
struct Point { int i,j,prev; double score; };
// Zero-cost skips reduce MEA to a maximum-weight strictly increasing chain.
// Freeze the Fenwick tree within each row to forbid matching a residue twice.
struct Chain {
    vector<Peak> tree;
    vector<Point> trace;
    int begin=0;
    bool traceback;
    Chain(int width,bool trace_on):tree(width+1),traceback(trace_on){}
    Peak best(int end)const{
        Peak b;
        for(int j=end;j>0;j-=j&-j) if(tree[j].score>b.score)b=tree[j];
        return b;
    }
    void hit(int i,int j,double v){
        auto b=best(j);
        trace.push_back({i,j,b.index,v+b.score});
    }
    void commit(){
        for(int k=begin;k<int(trace.size());k++){
            auto &p=trace[k];
            for(int j=p.j+1;j<int(tree.size());j+=j&-j)
                if(p.score>tree[j].score)tree[j]={p.score,k};
        }
        if(!traceback)trace.clear();
        begin=int(trace.size());
    }
    Peak last()const{return best(int(tree.size())-1);}
    int expand(int h,int w,vector<int>&x,vector<int>&y)const{
        int i=h,j=w,k=last().index,t=0;
        x.resize(h);y.resize(w);
        while(k>=0 || i || j){
            int r=k>=0?trace[k].i:-1,c=k>=0?trace[k].j:-1;
            if(i==r+1 && j==c+1){
                x[--i]=t;y[--j]=t;k=trace[k].prev;
            }else{
                if(i>r+1)x[--i]=t;
                if(j>c+1)y[--j]=t;
            }
            ++t;
        }
        for(int& e:x)e=t-1-e;
        for(int& e:y)e=t-1-e;
        return t;
    }
};
inline double similarity(const Matrix& a){
    Chain c(a.cols,false);
    for(int i=0;i<a.rows;i++){
        for(int t=a.start[i];t<a.start[i+1];t++)c.hit(i,a.edges[t].col,a.edges[t].p);
        c.commit();
    }
    return c.last().score/std::min(a.rows,a.cols);
}
// A masked sparse product. No fill outside the fixed posterior support.
// Iterate consecutive rows together to keep the z-dependent adjacency
// lists hot. Per-worker accumulation fits into about 128 KiB. A cell
// still sees the same neighbors in the same order.
inline vector<double> relax(const Grid& a,int n,int x,int y){
    const auto& out=a[x*n+y];
    vector<double> next(out.edges.size());
    int stride=out.cols;
    int block=std::max(1,std::min(out.rows,16384/stride));
    vector<double> tile(size_t(stride)*block);
    for(int lo=0;lo<out.rows;lo+=block){
        int hi=std::min(out.rows,lo+block);
        for(int i=lo;i<hi;i++){
            double* tmp=tile.data()+size_t(i-lo)*stride;
            for(int k=out.start[i];k<out.start[i+1];k++)
                tmp[out.edges[k].col]=2*out.edges[k].p;
        }
        for(int z=0;z<n;z++){
            if(z==x || z==y)continue;
            const auto& l=a[x*n+z];const auto& r=a[z*n+y];
            for(int i=lo;i<hi;i++){
                if(out.start[i]==out.start[i+1])continue;
                double* tmp=tile.data()+size_t(i-lo)*stride;
                for(int k=l.start[i];k<l.start[i+1];k++){
                    Arc h=l.edges[k];
                    for(int e=r.start[h.col];e<r.start[h.col+1];e++){
                        Arc p=r.edges[e];
                        tmp[p.col]+=h.p*p.p;
                    }
                }
            }
        }
        for(int i=lo;i<hi;i++){
            double* tmp=tile.data()+size_t(i-lo)*stride;
            for(int k=out.start[i];k<out.start[i+1];k++)next[k]=tmp[out.edges[k].col]/n;
        }
    }
    return next;
}
struct Group { vector<int> rows; int width=0; };
// Store only residue-to-column maps. Never construct gapped strings in a trial.
struct Projector {
    const Grid& a;
    int n;
    Maps pos;
    int threads;
    struct Buffer {
        vector<int> tags,active;
        vector<double> accum;
        void clear(int width){tags.assign(width,-1);accum.resize(width);}
    };
    vector<Buffer> buffers;
    vector<vector<Arc>> pending;
    Projector(const Grid& g,int count,int nt):a(g),n(count),pos(n),threads(nt),buffers(nt){}
    // Compact both proposed subsets in one pass over the residue coordinates.
    Group project(const vector<int>& ids,int width,Maps& copy)const{
        vector<int> code(width);
        for(int r:ids)for(int c:pos[r])code[c]=1;
        int w=0;
        for(auto& c:code) if(c)c=w++;
        for(int r:ids){
            copy[r].resize(pos[r].size());
            for(size_t i=0;i<pos[r].size();i++)copy[r][i]=code[pos[r][i]];
        }
        return {ids,w};
    }
    Group join(const Group& l,const Group& r,Maps& p,bool refine=false){
        // Linked lists of residues occupying each left column.
        struct Item {int row,off,next;};
        vector<int> head(l.width,-1); vector<Item> index;
        size_t cnt=0;for(int x:l.rows)cnt+=p[x].size();
        index.reserve(cnt);
        for(int x:l.rows)for(int i=0;i<int(p[x].size());i++){
            int c=p[x][i]; index.push_back({x,i,head[c]});head[c]=int(index.size())-1;
        }
        Chain dp(r.width,true);
        double old=0;
        vector<int> originL,originR;
        if(refine){
            originL.resize(l.width);originR.resize(r.width);
            for(int x:l.rows)for(size_t i=0;i<p[x].size();i++)originL[p[x][i]]=pos[x][i];
            for(int x:r.rows)for(size_t i=0;i<p[x].size();i++)originR[p[x][i]]=pos[x][i];
        }
        const int team=refine && n>=3 ? std::min(threads,1+int(cnt*r.rows.size()/32768)):1;
        for(int j=0;j<team;j++)buffers[j].clear(r.width);
        auto scores=[&](int i,Buffer& buf){
            auto& tags=buf.tags;
            auto& accum=buf.accum;
            auto& active=buf.active;
            active.clear();
            for(int h=head[i];h!=-1;h=index[h].next){
                auto it=index[h];
                for(int y:r.rows){
                    const auto& mx=a[it.row*n+y];
                    const auto& m=p[y];
                    for(int k=mx.start[it.off];k<mx.start[it.off+1];k++){
                        const auto e=mx.edges[k];int j=m[e.col];
                        if(tags[j]!=i){tags[j]=i;active.push_back(j);accum[j]=e.p;}
                        else accum[j]+=e.p;
                    }
                }
            }
            std::sort(active.begin(),active.end());
        };
        auto push=[&](int i,int j,double v){
            if(refine && originL[i]==originR[j])old+=v;
            if(v>0)dp.hit(i,j,v);
        };
        if(team==1){
            for(int i=0;i<l.width;i++){
                scores(i,buffers[0]);
                for(int j:buffers[0].active)push(i,j,buffers[0].accum[j]);
                dp.commit();
            }
        }else{
            // Independent score rows, fixed order inside every cell.
            // Commit to the chain in original order irrespective of scheduling.
            pending.resize(l.width);
            exact::parallel_jobs(team,(l.width+7)/8,[&](int group,int worker){
                auto& buf=buffers[worker];
                for(int i=8*group;i<std::min(l.width,8*group+8);i++){
                    scores(i,buf);
                    auto& dst=pending[i];dst.clear();
                    for(int j:buf.active)dst.push_back({j,buf.accum[j]});
                }
            });
            for(int i=0;i<l.width;i++){
                for(auto arc:pending[i])push(i,arc.col,arc.p);
                dp.commit();
            }
        }
        if(refine && dp.last().score<=old+1e-12*std::max(1.,old))return {};
        vector<int> t,u;
        int width=dp.expand(l.width,r.width,t,u);
        for(int x:l.rows)for(auto& v:p[x])v=t[v];
        for(int y:r.rows)for(auto& v:p[y])v=u[v];
        Group out=l;
        out.width=width;
        out.rows.insert(out.rows.end(),r.rows.begin(),r.rows.end());
        return out;
    }
    int progressive(vector<double> s,const vector<vector<int>>& seqs){
        vector<Group> g(n);
        for(int i=0;i<n;i++){
            g[i]={{i},int(seqs[i].size())};
            pos[i].resize(g[i].width);
            std::iota(pos[i].begin(),pos[i].end(),0);
        }
        // Biased linkage, d'=.9 min(d1,d2)+.1 mean(d1,d2).
        for(int it=1;it<n;it++){
            double mx=-1;int x=-1,y=-1;
            for(int i=0;i<n;i++)if(g[i].width)
                for(int j=i+1;j<n;j++)if(g[j].width && s[i*n+j]>mx)
                    {mx=s[i*n+j];x=i;y=j;}
            if(x<0)throw std::runtime_error("invalid similarity");
            for(int k=0;k<n;k++) if(k!=x&&k!=y&&g[k].width){
                double p=s[x*n+k],q=s[y*n+k];
                s[x*n+k]=s[k*n+x]=.9*std::max(p,q)+.05*(p+q);
            }
            g[x]=join(g[x],g[y],pos);g[y]={};
        }
        return g[0].width;
    }
    int improve(int width,int rounds,bool full,int& trials,int& accepted){
        std::mt19937 engine(5489);
        Maps scratch(n);
        int stale=0;
        for(int t=0;t<rounds && (full||stale<8);++t){
            vector<int> l,r;
            for(int i=0;i<n;i++)((engine()&1)?l:r).push_back(i);
            if(l.empty()||r.empty())continue;
            ++trials;
            auto gl=project(l,width,scratch),gr=project(r,width,scratch);
            int w=join(gl,gr,scratch,true).width;
            if(w){width=w;pos.swap(scratch);stale=0;++accepted;}
            else ++stale;
        }
        return width;
    }
};
inline double tick(){
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
inline int align(const vector<std::string>& seq,int threads,int rounds,int iters,bool full,Maps& pos,bool gpu=false,bool report=true){
    double begin=tick();
    const int n=int(seq.size());
    if(n>512) throw std::length_error("Accurate requires <=512 distinct rows, use Exact for large families");
    long long letters=0,cells=0;
    vector<Pair> ids;
    Model model; Maps data;
    for(int i=0;i<n;i++){
        if(seq[i].size()>8192)throw std::length_error("Accurate length limit: 8192");
        cells+=letters*seq[i].size();letters+=seq[i].size();
        for(int j=i+1;j<n;j++)ids.emplace_back(i,j);
        data.push_back(model.encode(seq[i]));
    }
    if(cells>8000000000LL || (n-1)*letters>32000000)
        throw std::length_error("Accurate posterior work limit, use Exact for large families");
    Grid a(n*n);vector<double> sim(n*n);
    std::atomic<size_t> arcs{0};
    auto pairs=[&](auto worker){
        exact::parallel_jobs(std::min(threads,16),int(ids.size()),[&](int t,int){
            auto [x,y]=ids[t];worker(x,y);
        });
    };
    pairs([&](int x,int y){
        Matrix p=posterior(model,data[x],data[y]);
        if((arcs+=p.edges.size())>30000000)throw std::length_error("Accurate sparse storage limit");
        sim[x*n+y]=sim[y*n+x]=similarity(p);
        a[y*n+x]=p.transpose();a[x*n+y]=std::move(p);
    });
    double post=tick();
#ifdef EXACT_CUDA
    if(gpu && rounds && n>2 && arcs.load())on_device(a,data,rounds);
    else
#endif
    for(int pass=0;pass<rounds;pass++){
        // One scalar per unordered edge is sufficient for the next iteration.
        // Keep both CSR patterns. Publish in a separate parallel phase.
        vector<vector<double>> next(ids.size());
        exact::parallel_jobs(std::min(threads,16),int(ids.size()),[&](int id,int){
            const auto [x,y]=ids[id];
            next[id]=relax(a,n,x,y);
        });
        exact::parallel_jobs(std::min(threads,16),int(ids.size()),[&](int id,int){
            const auto [x,y]=ids[id];
            auto& f=a[x*n+y];auto& b=a[y*n+x];auto cur=b.start;
            for(int i=0;i<f.rows;i++)for(int k=f.start[i];k<f.start[i+1];k++){
                auto& e=f.edges[k];
                auto& rev=b.edges[cur[e.col]++];
                if(rev.col!=i) throw std::logic_error("inconsistent posterior transpose");
                e.p=rev.p=next[id][k];
            }
        });
    }
    double cons=tick();
    Projector pr(a,n,std::min(threads,16));int width=pr.progressive(std::move(sim),data);
    double merged=tick();
    int trials=0,accepted=0;
    if(n>2)width=pr.improve(width,iters,full,trials,accepted);
    pos=std::move(pr.pos);
    for(int i=0;i<n;i++){
        if(pos[i].size()!=seq[i].size() || pos[i].empty() || pos[i].front()<0 || pos[i].back()>=width ||
           std::adjacent_find(pos[i].begin(),pos[i].end(),std::greater_equal<int>())!=pos[i].end())
            throw std::runtime_error("Accurate produced invalid residue coordinates");
    }
    if(report)std::cerr<<"mode=accurate backend="<<(gpu && rounds && n>2 && arcs.load()?"cuda-consistency":"cpu")
             <<" pair_cells="<<cells<<" arcs="<<arcs.load()
             <<" consistency="<<rounds<<" proposals="<<trials<<" accepted="<<accepted
             <<" posterior_s="<<post-begin<<" consistency_s="<<cons-post<<" merge_s="<<merged-cons
             <<" refine_s="<<tick()-merged<<" width="<<width<<"\n";
    return width;
}
} // namespace warp_prob
