// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <cstdint>
#include <string>
#include <vector>
namespace exact {
using Score=int64_t;
enum {GO=25,GE=26,TE=27,TO=28};
struct Col { int n[32]{}; Score score[32]{}; };
struct Profile {
    int rows=0;
    uint64_t nz=0;
    std::vector<Col> c;
    int width()const{return int(c.size())-1;}
};
struct Scoring { Score go,ge,to,te; Score matrix[24][24]; };
Profile leaf(const std::string& seq,const Scoring& s);
Profile combine(const Profile& a,const Profile& b,const std::string& path,const Scoring& s);
struct TraceStats {
    uint64_t cells=0,extra=0,peak=0,full=0,blocked=0,steps=0,simd=0,waves=0,wave_cells=0;
};
extern bool vectorize;
bool cuda_available();
using Rows=std::vector<std::string>;
bool optimize_gaps(Rows&,const std::vector<uint64_t>&);
Score total_score(const Rows&,const Scoring&);
Score total_score_profile(const Rows&,const Scoring&,const Profile&);
std::string guided_path(const Profile&,const Profile&,const Scoring&,const std::vector<int>&,const std::vector<int>&);
void refine(std::vector<std::vector<int>>&,int&,const Rows&,const Rows&,const std::vector<int>&,const Scoring&,int,size_t);
std::string wave_path(const Profile&,const Profile&,const Scoring&,TraceStats&);
std::string align_path(const Profile&,const Profile&,const Scoring&,size_t,TraceStats&);
}
