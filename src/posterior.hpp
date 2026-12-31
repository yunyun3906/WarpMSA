// SPDX-License-Identifier: GPL-3.0-only
// Five-state pair HMM, short and long gaps. Transition probabilities and
// joint amino-acid frequencies follow MUSCLE v5.3 (Edgar 2022).
#pragma once
#include "emissions.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>
#include <string>
namespace warp_prob {
using std::vector;
struct Arc { int col; double p; };
struct Matrix {
    int rows=0,cols=0;
    vector<int> start;
    vector<Arc> edges;
    Matrix()=default;
    Matrix(int m,int n):rows(m),cols(n),start(m+1){}
    Matrix transpose() const {
        Matrix t(cols,rows);
        for(auto x:edges) ++t.start[x.col+1];
        for(int j=0;j<cols;j++) t.start[j+1]+=t.start[j];
        auto it=t.start;
        t.edges.resize(edges.size());
        for(int i=0;i<rows;i++)
            for(int h=start[i];h<start[i+1];h++){
                auto x=edges[h]; t.edges[it[x.col]++]={i,x.p};
            }
        return t;
    }
};
struct Model {
    std::array<int,256> idx{};
    double odds[21*21];
    Model(){
        std::string abc="ACDEFGHIKLMNPQRSTVWY";
        idx.fill(20);
        double mass=0,s[20]={};
        for(int i=0;i<20;i++){
            idx[(unsigned)abc[i]]=i;
            for(auto p:joint[i]){s[i]+=p;mass+=p;}
        }
        for(int i=0;i<=20;i++)
            for(int j=0;j<=20;j++)
                odds[i*21+j]=(i==20 || j==20)?1.0:mass*joint[i][j]/(s[i]*s[j]);
    }
    vector<int> encode(const std::string& seq)const{
        vector<int> r;
        for(unsigned char c:seq) r.push_back(idx[c]);
        return r;
    }
};
struct Hit { int i,j;double p; };
// Divide all path weights by the product of marginal residue probabilities.
// Match odds remain, gap emissions cancel. Store *pre-emission* match
// weights on the forward pass, then evaluate reversal in the other direction.
// Q is the sum of weights that can enter a match on the next diagonal pair.
struct Diagonal {
    vector<double> m,x,y,u,v,q;
    explicit Diagonal(int len):m(len),x(len),y(len),u(len),v(len),q(len){}
    void clear(int i){m[i]=x[i]=y[i]=u[i]=v[i]=q[i]=0;}
};
inline Matrix posterior(const Model& model,const vector<int>& a,const vector<int>& b,
                        double threshold=.01){
    const int n=int(a.size()),m=int(b.size()),D=n+m;
    if(!n || !m || size_t(n)*m>16000000) throw std::length_error("pair HMM grid limit");
    // d = i+j. Only cells with both indices positive can emit a match.
    vector<size_t> offset(D+2);
    for(int d=2;d<=D;d++)
        offset[d+1]=offset[d]+std::min(n,d-1)-std::max(1,d-m)+1;
    vector<double> pre(size_t(n)*m);
    vector<int> scale(D+1);
    vector<Hit> hits;
    hits.reserve(3*std::min(m,n));
    double z=0;int terminal=0;
    constexpr double ms=.012,ml=.008,sm=.65,lm=.10;
    for(int rev=0;rev<=1;rev++){
        // Detailed balance makes the two sweeps identical except at the
        // terminal potentials. pi_gap/pi_match = open / close.
        const double is=rev?.02*(ms/sm):.02,il=rev?.18*(ml/lm):.18;
        Diagonal p(n+2),cur(n+2);
        vector<double> q(n+2);q[0]=.60;
        p.x[1]=p.y[0]=is;p.u[1]=p.v[0]=il;
        p.q[0]=p.q[1]=sm*is+lm*il;
        int exp=0;
        vector<int> xx(n+1),yy(m+1);
        for(int i=1;i<=n;i++) xx[i]=21*a[rev?n-i:i-1];
        for(int j=1;j<=m;j++) yy[j]=b[rev?m-j:j-1];
        for(int d=2;d<=D;d++){
            int l=std::max(1,d-m),r=std::min(n,d-1);
            if(d<=m){
                cur.clear(0);cur.y[0]=.35*p.y[0];cur.v[0]=.90*p.v[0];
                cur.q[0]=sm*cur.y[0]+lm*cur.v[0];
            }
            if(d<=n){
                cur.clear(d);cur.x[d]=.35*p.x[d-1];cur.u[d]=.90*p.u[d-1];
                cur.q[d]=sm*cur.x[d]+lm*cur.u[d];
            }
            const double* odds=model.odds;
            // The live coordinates of both predecessor diagonals always
            // cover [l-1,r-1] for d-2 and [l-1,r] for d-1.
            double peak=0;
#ifdef _OPENMP
            #pragma omp simd reduction(max:peak)
#endif
            for(int i=l;i<=r;i++){
                double h=q[i-1]*odds[xx[i]+yy[d-i]];
                double x=ms*p.m[i-1]+.35*p.x[i-1],y=ms*p.m[i]+.35*p.y[i];
                double u=ml*p.m[i-1]+.90*p.u[i-1],v=ml*p.m[i]+.90*p.v[i];
                cur.m[i]=h;cur.x[i]=x;cur.y[i]=y;cur.u[i]=u;cur.v[i]=v;
                cur.q[i]=.96*h+sm*(x+y)+lm*(u+v);
                peak=std::max(peak,cur.q[i]);
            }
            if(!rev){
                std::copy_n(q.data()+l-1,r-l+1,pre.data()+offset[d]);scale[d]=exp;
            }else{
                int od=D+2-d;
                auto left=pre.data()+offset[od];
                int e=exp+scale[od]-terminal;
                if(e>970) throw std::runtime_error("posterior dynamic range");
                const double mult=std::ldexp(1.0,e)/z;
                for(int i=l;i<=r;i++){
                    double v=(left[r-i]*mult)*cur.m[i];
                    if(v>=threshold){
                        if(v>1.0000001) throw std::runtime_error("invalid posterior");
                        hits.push_back({n-i,m-d+i,std::min(1.,v)});
                    }
                }
            }
            if(d==D){
                if(!rev){
                    terminal=exp;
                    z=.6*cur.m[n]+.02*(cur.x[n]+cur.y[n])+.18*(cur.u[n]+cur.v[n]);
                    if(!(z>0&&std::isfinite(z)))throw std::runtime_error("invalid pair normalizer");
                }
                break;
            }
            std::swap(q,p.q);std::swap(p,cur);
            // Rescale live diagonals together, rarely. No logarithms per cell.
            if(peak>0x1p240 || (peak>0 && peak<0x1p-240)){
                int k=peak>1?240:-240;double f=std::ldexp(1.,-k);
                exp+=k;
                for(int i=std::max(0,d-1-m);i<=std::min(d-1,n);i++) q[i]*=f;
                for(int i=std::max(0,d-m);i<=std::min(d,n);i++){
                    p.m[i]*=f;p.x[i]*=f;p.y[i]*=f;p.u[i]*=f;p.v[i]*=f;p.q[i]*=f;
                }
            }
        }
    }
    Matrix out(n,m);
    for(auto h:hits)++out.start[h.i+1];
    for(int i=0;i<n;i++)out.start[i+1]+=out.start[i];
    auto it=out.start;out.edges.resize(hits.size());
    // Reverse sweep visits each original row in decreasing column order.
    for(auto h=hits.rbegin();h!=hits.rend();++h)out.edges[it[h->i]++]={h->j,h->p};
    return out;
}
} // namespace warp_prob
