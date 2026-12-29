// SPDX-License-Identifier: GPL-3.0-only
// Column algebra for progressive protein alignment. Semantics checked against
// FAMSA 2.8.22 (Deorowicz, Debudaj-Grabysz and Gudys). No row objects, child
// mutation, or list of per-sequence gap insertions is needed during a merge.
#include "common.hpp"
#include <algorithm>
#include <climits>
#include <stdexcept>

namespace exact {
namespace {
constexpr int gaps = 30;  // included in sparsity, excluded from pair scoring

inline void gap_scores(Col& c, int residues, const Scoring& s) {
    c.score[GO] = residues * s.go;
    c.score[GE] = residues * s.ge;
    c.score[TO] = residues * s.to;
    c.score[TE] = residues * s.te;
}

// Every gap opening in a column immediately following an insertion is now
// an extension. This leaves the residue counts and gap totals unchanged.
inline Score extend(Col& dst, const Col& source, const Scoring& s) {
    const int u = source.n[GO], v = source.n[TO];
    dst.n[GO] -= u;
    dst.n[GE] += u;
    dst.n[TO] -= v;
    dst.n[TE] += v;
    return u * (s.ge - s.go) + v * (s.te - s.to);
}

// Insert immediately after 'cut' consumed columns. Classify gaps using
// aggregates invariant under earlier opening-to-extension conversions.
inline Score insert(Col& dst, const Profile& p, int cut, bool again, const Scoring& s) {
    const int* left = p.c[cut].n;
    const int tail = left[TO] + left[TE];
    const int terminal = cut == 0 || cut == p.width()
        ? p.rows : tail + p.c[cut + 1].n[TO];
    const int te = again ? terminal : tail;
    const int ge = again ? p.rows - terminal : left[GO] + left[GE];
    const int to = terminal - te;
    const int go = p.rows - terminal - ge;
    dst.n[GO] += go;
    dst.n[GE] += ge;
    dst.n[TO] += to;
    dst.n[TE] += te;
    dst.n[gaps] += p.rows;
    return go*s.go + ge*s.ge + to*s.to + te*s.te;
}
} // namespace

Profile leaf(const std::string& seq, const Scoring& s) {
    if (seq.empty() || seq.size() >= INT_MAX)
        throw std::invalid_argument("profile requires a nonempty encoded sequence of supported length");
    Profile out;
    out.rows = 1;
    out.nz = seq.size();
    out.c.resize(seq.size() + 1);
    gap_scores(out.c[0], 1, s);
    size_t i = 0;
    for (unsigned char x : seq) {
        if (x >= 24) throw std::invalid_argument("invalid encoded residue");
        Col& col = out.c[++i];
        col.n[x] = 1;
        std::copy_n(s.matrix[x], 24, col.score);
        gap_scores(col, 1, s);
    }
    return out;
}

Profile combine(const Profile& a, const Profile& b, const std::string& path, const Scoring& s) {
    if (a.rows <= 0 || b.rows <= 0 || a.rows > INT_MAX-b.rows ||
        path.size() >= INT_MAX || a.c.size() < 2 || b.c.size() < 2 ||
        path.size() > a.c.size() + b.c.size() - 2)
        throw std::invalid_argument("invalid profile dimensions");
    Profile out;
    out.rows = a.rows + b.rows;
    out.c.resize(path.size() + 1);
    gap_scores(out.c[0], out.rows, s);
    int i = 0, j = 0, k = 0;
    char prev = 'D';
    for (char step : path) {
        if ((step != 'H' && step != 'V' && step != 'D') ||
            (step != 'H' && i >= a.width()) || (step != 'V' && j >= b.width()))
            throw std::invalid_argument("trace overrun or invalid step");
        Col& col = out.c[++k];
        Score delta = 0;
        if (step == 'D') {
            const Col& x = a.c[++i];
            const Col& y = b.c[++j];
            for (int t=0; t<32; ++t) {
                col.n[t] = x.n[t] + y.n[t];
                col.score[t] = x.score[t] + y.score[t];
            }
            if (prev != 'D') delta = extend(col, prev == 'H' ? x : y, s);
        } else {
            const bool h = step == 'H';
            const Col& x = h ? b.c[++j] : a.c[++i];
            col = x;
            delta = insert(col, h ? a : b, h ? i : j, prev == step, s);
            if (prev != 'D' && prev != step) delta += extend(col, x, s);
        }
        if (delta) for (int t=0; t<24; ++t) col.score[t] += delta;
        unsigned count = 0;
        for (int n : col.n) count += n != 0;
        out.nz += count;
        prev = step;
    }
    if (i != a.width() || j != b.width()) throw std::invalid_argument("incomplete trace");
    return out;
}
} // namespace exact

#ifdef EXACT_PROFILE_SELFTEST
// Standalone test: compile just this translation unit with the flag above.
// Recount all columns from materialized rows independently of the merge code.
#include <iostream>
namespace {
using namespace exact;
using Rows = std::vector<std::string>;
void verify(const Profile& p, const Rows& rows, const Scoring& s) {
    uint64_t nz = 0;
    if (p.rows != int(rows.size()) || p.width() != int(rows[0].size()))
        throw std::runtime_error("size");
    for (int i=0; i<=p.width(); ++i) {
        Col ref;
        for (const auto& row : rows) {
            if (i && row.at(i-1) == '-') {
                bool ext = i > 1 && row[i-2] == '-';
                bool term = i-1 < int(row.find_first_not_of('-')) || i-1 > int(row.find_last_not_of('-'));
                int t = term ? (ext ? TE : TO) : (ext ? GE : GO);
                ++ref.n[t]; ++ref.n[30];
                Score penalty = term ? (ext ? s.te : s.to) : (ext ? s.ge : s.go);
                for (int k=0; k<24; ++k) ref.score[k] += penalty;
            } else {
                if (i) {
                    int x = row.at(i-1) - 'A';
                    ++ref.n[x];
                    for (int k=0; k<24; ++k) ref.score[k] += s.matrix[x][k];
                }
                ref.score[GO] += s.go; ref.score[GE] += s.ge;
                ref.score[TE] += s.te; ref.score[TO] += s.to;
            }
        }
        for (int k=0; k<32; ++k) {
            nz += ref.n[k] != 0;
            if (ref.n[k] != p.c[i].n[k] || ref.score[k] != p.c[i].score[k])
                throw std::runtime_error("counter or score mismatch");
        }
    }
    if (nz != p.nz) throw std::runtime_error("nz");
}
int enumerate(const Profile& a, const Profile& b, const Rows& rows,
              const Scoring& s, int i, int j, std::string path) {
    if (i || j) {
        int n=0;
        if (i) n += enumerate(a,b,rows,s,i-1,j,path+'V');
        if (j) n += enumerate(a,b,rows,s,i,j-1,path+'H');
        if (i && j) n += enumerate(a,b,rows,s,i-1,j-1,path+'D');
        return n;
    }
    Rows projected(rows.size());
    for (size_t k=0; k<rows.size(); ++k) {
        size_t cursor=0;
        for (char c : path) projected[k] += c == (int(k)<a.rows ? 'H' : 'V') ? '-' : rows[k].at(cursor++);
    }
    verify(combine(a,b,path,s),projected,s);
    return 1;
}
}
int main() {
    Scoring s{};
    s.go=-13; s.ge=-3; s.to=-5; s.te=-2;
    for(int i=0;i<24;++i) for(int j=0;j<24;++j) s.matrix[i][j]=i*24+j-80;
    auto x=leaf(std::string{char(0),char(1),char(2)},s);
    auto y=leaf(std::string{char(3),char(4),char(23)},s);
    verify(x,{"ABC"},s);
    auto a=combine(x,y,"HDVHV",s);
    auto b=combine(y,x,"VHDHV",s);
    Rows rows{"-AB-C","DE-X-","D-E-X","-ABC-"};
    verify(a,{rows[0],rows[1]},s);
    verify(b,{rows[2],rows[3]},s);
    int n=enumerate(a,b,rows,s,a.width(),b.width(),"");
    if (n != 1683) throw std::runtime_error("incomplete enumeration");
    for (const auto& bad : {"DD","DDDZ","DDDDDD"}) {
        try { combine(a,b,bad,s); throw std::runtime_error("accepted malformed path"); }
        catch (const std::invalid_argument&) {}
    }
    std::cout << "profile tests passed for " << n << " paths\n";
}
#endif
