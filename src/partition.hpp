// SPDX-License-Identifier: GPL-3.0-only
// This header is included only in the internal refinement namespace.
struct Part {
    Index indices,mapping;
    Rows rows;
    Profile p;
    bool rotated=false;
    void prepare(const Rows& all,const std::vector<Index>& coords,const Scoring& s){
        const int width=int(all[0].size());
        Index compact(width);
        for(int r:indices)for(int x:coords[r]) compact[x]=1;
        mapping.reserve(width+1);mapping.push_back(0);
        for(int j=0;j<width;++j) if(compact[j]){
            compact[j]=int(mapping.size());
            mapping.push_back(j+1);
        }
        const int k=int(mapping.size())-1;
        demand(k>0,"empty partition");
        p.rows=int(indices.size());p.c.resize(k+1);
        rows.reserve(indices.size());
        size_t pitch=(indices.size()+63)/64;
        std::vector<uint64_t> mask(size_t(k)*pitch);
        // Half-open runs of gaps in one-based column space. Count an
        // opening and mark the extension range by its difference endpoints.
        auto span=[&](int begin,int end,bool terminal){
            if(begin>=end) return;
            ++p.c[begin].n[terminal?TO:GO];
            if(begin+1<end){
                int t=terminal?TE:GE;
                ++p.c[begin+1].n[t];
                if(end<=k)--p.c[end].n[t];
            }
        };
        for(size_t h=0;h<indices.size();++h){
            int r=indices[h],last=0;
            auto& row=rows.emplace_back(k,gap);
            const uint64_t bit=uint64_t(1)<<(h&63);
            for(int x:coords[r]){
                const int j=compact[x];
                const unsigned char t=all[r][x];
                span(last+1,j,last==0);
                ++p.c[j].n[t];
                row[j-1]=char(t);
                mask[size_t(j-1)*pitch+(h>>6)]|=bit;
                last=j;
            }
            span(last+1,k+1,true);
        }
        int inside=0,outside=0;
        for(int j=0;j<=k;++j){
            auto& col=p.c[j];auto* n=col.n;
            n[GE]=(inside+=n[GE]);n[TE]=(outside+=n[TE]);
            Score charge=n[GO]*s.go+n[GE]*s.ge+n[TO]*s.to+n[TE]*s.te;
            int live=p.rows-n[GO]-n[GE]-n[TO]-n[TE];
            std::fill_n(col.score,24,charge);
            for(int t=0;t<24;++t) if(n[t]){
                ++p.nz;
                for(int h=0;h<24;++h)col.score[h]+=n[t]*s.matrix[t][h];
            }
            p.nz+=(n[GO]!=0)+(n[GE]!=0)+(n[TO]!=0)+(n[TE]!=0);
            col.score[GO]=live*s.go;col.score[GE]=live*s.ge;
            col.score[TO]=live*s.to;col.score[TE]=live*s.te;
        }
        // Preserve the reference's pre-exchange statistics for the DP.
        rotated=optimize_gaps(rows,mask);
    }
    struct Run {int source,dest,size;};
    std::vector<Run> runs;
    bool plan(const std::string& path,char skip){
        bool equal=!rotated;
        int j=0;
        for(int x=0;x<int(path.size());++x) if(path[x]!=skip){
            if(x==0 || path[x-1]==skip) runs.push_back({j,x,0});
            ++runs.back().size;
            ++j;
            demand(j<=p.width(),"trace overrun");
            equal&=mapping[j]==x+1;
        }
        demand(j==p.width(),"trace did not consume profile");
        return equal;
    }
    void apply(size_t width,Rows& proposal){
        for(size_t h=0;h<rows.size();++h){
            auto& dst=proposal[indices[h]];
            if(width==rows[h].size())dst=std::move(rows[h]);
            else{
                dst.assign(width,gap);
                for(auto r:runs)
                    std::copy_n(rows[h].data()+r.source,r.size,dst.data()+r.dest);
            }
        }
    }
};
