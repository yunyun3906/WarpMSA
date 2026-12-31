// SPDX-License-Identifier: GPL-3.0-only
#include "common.hpp"
#include "gzip.hpp"
#include "dispatch.hpp"
#include "tree.hpp"
#include "newick.hpp"
#include "pfasum.hpp"
#include "accurate.hpp"
#include <algorithm>
#include <atomic>
#include <charconv>
#include <cstdio>
#include <cstring>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <memory>
#include <numeric>
#include <stdexcept>
#include "parallel.hpp"
#include "isa.hpp"
#include <mutex>
#include <unordered_set>
#include <string_view>
#include <thread>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
#ifdef __linux__
#include <sched.h>
#endif

namespace exact {
using namespace std;
using Tree=vector<pair<int,int>>;
size_t wave_min=SIZE_MAX;
std::mutex wave_slot;
const string alphabet="ARNDCQEGHILKMFPSTWYVBZX*";
double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
void require(bool ok,const char *msg){if(!ok) throw runtime_error(msg);}
struct Input {
    vector<string> names,raw,encoded,upper;
    vector<int> repr,id;
    explicit Input(const string& path){
        SequenceStream reader(path);
        istream f(&reader);
        f.exceptions(ios::badbit);
        require(bool(f),"cannot open input");
        string line;
        while(getline(f,line)){
            if(!line.empty() && line.back()=='\r') line.pop_back();
            if(line.empty()) continue;
            if(line[0]=='>'){
                require(line.size()>1 && names.size()<10000000,"empty label or row limit exceeded");
                names.push_back(line.substr(1));
                raw.emplace_back(); encoded.emplace_back();
                continue;
            }
            require(!names.empty(),"sequence before first FASTA label");
            for(unsigned char c:line){
                unsigned char u=c>='a' && c<='z'?c-32:c;
                size_t code=u=='U'?22:alphabet.find(char(u));
                require(code<24,"expected unaligned protein (ARNDCQEGHILKMFPSTWYVBZX*U)");
                raw.back().push_back(char(c)); encoded.back().push_back(char(code));
            }
        }
        require(f.eof() && !f.bad() && !raw.empty(),"input error or empty FASTA");
        reader.close();
        for(auto& s:raw) require(!s.empty() && s.size()<=1000000,"invalid row length");
    }
    void group(){
        vector<int> order(raw.size());
        iota(order.begin(),order.end(),0);
        stable_sort(order.begin(),order.end(),[&](int i,int j){
            const auto &x=encoded[i],&y=encoded[j];
            return x.size()!=y.size()?x.size()>y.size():x<y;
        });
        id.resize(order.size());
        size_t mixed=0;
        for(int i:order){
            if(repr.empty() || encoded[i]!=encoded[repr.back()]){
                repr.push_back(i);
                auto seq=encoded[i];
                for(char& x:seq) x=alphabet[uint8_t(x)];
                upper.push_back(std::move(seq));
            } else if(raw[i]!=raw[repr.back()]) {
                const auto& x=raw[i]; const auto& y=raw[repr.back()];
                for(size_t j=0;j<x.size();++j)
                    require((x[j]&0xdf)==(y[j]&0xdf),"U/X collision in duplicate group");
                ++mixed;
            }
            id[i]=int(repr.size())-1;
        }
        cerr<<"rows="<<raw.size()<<" unique="<<repr.size()<<" duplicate_case_changes="<<mixed<<'\n';
    }
};
Scoring make_scoring(int n){
    const double factor=n<45?1.:1.+log2(double(n)/45.)/7.;
    Scoring s{Score(-14850*factor),Score(-1250*factor),Score(-660*factor),Score(-660*factor),{}};
    for(int i=0;i<24;++i) for(int j=0;j<24;++j) s.matrix[i][j]=pfasum[i][j];
    return s;
}
#include "blocks.hpp"
struct Metrics {
    TraceStats trace;
    uint64_t merges=0,pp=0,sp=0,ss=0;
    double dp=0,stats=0;
};
struct Plan {
    int n;
    Tree tree;
    vector<string> paths;
    vector<vector<int>> positions;
    int width=0;
    explicit Plan(Tree t):n(int(t.size())+1),tree(std::move(t)),paths(n-1),positions(n){}
    void run(const Input& data,int threads,size_t limit){
        vector<int> parent(2*n-1,-1),ready;
        vector<atomic<int>> wait(n-1);
        vector<Profile> profiles(n-1);
        for(int v=n;v<2*n-1;v++){
            auto [a,b]=tree[v-n];
            require(a>=0 && b>=0 && a<v && b<v && a!=b && parent[a]<0 && parent[b]<0,"invalid tree");
            parent[a]=parent[b]=v;
            int tasks=(a>=n)+(b>=n);
            wait[v-n]=tasks;
            if(!tasks) ready.push_back(v);
        }
        const Scoring s=make_scoring(int(data.names.size()));
        vector<Metrics> metrics(threads);
        atomic<bool> failed=false;
        exception_ptr error;
        // Only merges are scheduled. Leaves are built on demand. The last
        // finishing child acquires its sibling and takes over the parent.
        parallel_jobs(threads,int(ready.size()),[&](int r,int worker){
            try{
                Metrics& z=metrics[worker];
                auto take=[&](int x)->Profile{
                    if(x<n) return leaf(data.encoded[data.repr[x]],s);
                    return std::move(profiles[x-n]);
                };
                for(int v=ready[r];v>=n && !failed.load(memory_order_relaxed);){
                    double t=now();
                    auto& [u,w]=tree[v-n];
                    auto a=take(u), b=take(w);
                    if(paths[v-n].empty() && ((b.rows==1 && a.rows!=1) || (a.rows>1 && b.rows>1 &&
                        a.nz*b.width()>=b.nz*a.width()))){
                        swap(a,b); swap(u,w);
                    }
                    auto& path=paths[v-n];
                    z.merges++;
                    uint64_t cells=uint64_t(a.width())*b.width();
                    (a.rows>1?z.pp:b.rows>1?z.sp:z.ss)+=cells;
                    double before=now();
                    bool device=false;
#ifdef EXACT_WAVE
                    if(cells>=wave_min && cells<=limit && a.width()<=4096 && b.width()<=4096){
                        unique_lock<mutex> lease(wave_slot,try_to_lock);
                        if(lease.owns_lock()){
                            path=wave_path(a,b,s,z.trace);
                            ++z.trace.waves; z.trace.wave_cells+=cells; device=true;
                        }
                    }
#endif
                    if(!device && path.empty()) path=align_path(a,b,s,limit,z.trace);
                    double after=now();
                    if(parent[v]>=0) profiles[v-n]=combine(a,b,path,s);
                    z.dp+=after-before;
                    z.stats+=before-t+now()-after;
                    v=parent[v];
                    if(v<0 || wait[v-n].fetch_sub(1,memory_order_acq_rel)!=1) break;
                }
            } catch(...){
                if(!failed.exchange(true)) error=current_exception();
            }
        });
        if(error) rethrow_exception(error);
        Metrics total;
        for(auto z:metrics){
            auto &p=total.trace;
            p.cells+=z.trace.cells; p.extra+=z.trace.extra; p.steps+=z.trace.steps;
            p.full=max(p.full,z.trace.full); p.peak=max(p.peak,z.trace.peak); p.blocked+=z.trace.blocked;
            total.dp+=z.dp; total.stats+=z.stats; total.merges+=z.merges;
            p.waves+=z.trace.waves; p.wave_cells+=z.trace.wave_cells; p.simd+=z.trace.simd;
            total.pp+=z.pp; total.sp+=z.sp; total.ss+=z.ss;
        }
        require(total.merges==uint64_t(n-1),"incomplete progressive traversal");
        width=n==1?int(data.upper[0].size()):int(paths.back().size());
        auto& p=total.trace;
        cerr<<"simd="<<p.simd<<" waves="<<p.waves<<" wave_cells="<<p.wave_cells<<' ';
        cerr<<"merges="<<total.merges<<" ss_cells="<<total.ss<<" sp_cells="<<total.sp
            <<" pp_cells="<<total.pp<<" cells="<<p.cells<<" replay_cells="<<p.extra
            <<" trace_max="<<p.peak<<" plain_max="<<p.full<<" blocked="<<p.blocked
            <<" path_bytes="<<p.steps<<" dp_thread_s="<<total.dp<<" profile_thread_s="<<total.stats<<'\n';
    }
    void project(const Input& data){
        // An edge maps surviving positions to their columns in the root.
        // Expand each internal path exactly once, then release it.
        struct Work{int v; vector<int> pos;};
        vector<Work> stack;
        stack.push_back({2*n-2,vector<int>(width)});
        iota(stack.back().pos.begin(),stack.back().pos.end(),0);
        while(!stack.empty()){
            auto [v,p]=std::move(stack.back()); stack.pop_back();
            if(v<n){
                require(p.size()==data.upper[v].size(),"residue count mismatch");
                positions[v]=std::move(p);
                continue;
            }
            auto [a,b]=tree[v-n];
            string path=std::move(paths[v-n]);
            require(path.size()==p.size(),"trace length mismatch");
            auto length=[&](int k){return k<n?data.upper[k].size():paths[k-n].size();};
            vector<int> x,y;
            x.reserve(length(a)); y.reserve(length(b));
            for(size_t j=0;j<path.size();j++){
                if(path[j]!='H') x.push_back(p[j]);
                if(path[j]!='V') y.push_back(p[j]);
            }
            stack.push_back({a,std::move(x)});
            stack.push_back({b,std::move(y)});
            if(a<n || (b>=n && stack.back().pos.size()>stack[stack.size()-2].pos.size()))
                swap(stack.back(),stack[stack.size()-2]);
        }
    }
};
// Exclusive create: never truncate an existing alignment or the input.
struct Output {
    FILE *file;
    explicit Output(const string& filename)
#ifdef _WIN32
        :file(filename=="-"?stdout:_wfopen(native_path(filename).c_str(),L"wbx")){
        if(file==stdout) require(_setmode(_fileno(stdout),_O_BINARY)!=-1,"stdout binary mode");
#else
        :file(filename=="-"?stdout:fopen(filename.c_str(),"wbx")){
#endif
        require(file,"output exists or cannot create output file");
    }
    void put(const string& x){
        require(fwrite(x.data(),1,x.size(),file)==x.size(),"output write failed");
    }
    void finish(){auto p=file; file=nullptr; require(!(p==stdout?fflush(p):fclose(p)),"output close failed");}
    ~Output(){if(file && file!=stdout) fclose(file);}
};
void emit(Output& out,const Plan& plan,const Input& data,int threads,bool gzip){
    int width=plan.width;
    int stride=width+(width+59)/60;
    int chunk=clamp((2<<20)/stride,1,8192);
    vector<string> buffers(threads);
    for(int base=0;base<int(data.names.size());base+=chunk*threads){
        parallel_jobs(threads,threads,[&](int k,int){
            auto& block=buffers[k];
            block.clear();
            const int lo=base+k*chunk, hi=min<int>(lo+chunk,data.raw.size());
            for(int i=lo;i<hi;i++){
                int leaf=data.id[i];
                const auto& seq=data.raw[plan.n==1?i:data.repr[leaf]];
                const auto& pos=plan.positions[leaf];
                block+='>'; block+=data.names[i]; block+='\n';
                size_t off=block.size();
                block.append(stride,'-');
                char* p=block.data()+off;
                for(int j=60;j<stride;j+=61) p[j]='\n';
                p[stride-1]='\n';
                for(size_t j=0;j<pos.size();++j) p[pos[j]+pos[j]/60]=seq[j];
            }
            if(gzip) gzip_member(block);
        });
        for(auto& buf:buffers) out.put(buf);
    }
    out.finish();
}
constexpr const char* version="WarpMSA 0.3.0-dev (research preview)"
#ifdef WARPMSA_PANEL
    " [LCS: " WARPMSA_PANEL "]"
#else
    " [LCS: scalar]"
#endif
#ifdef _OPENMP
    " [OpenMP]"
#else
    " [C++ threads]"
#endif
#if defined(EXACT_WAVE)
    " [CPU + CUDA + experimental wave DP]";
#elif defined(EXACT_CUDA)
    " [CPU + CUDA]";
#else
    " [CPU]";
#endif
void help(const char *exe){
    cout<<version<<"\nAlign ungapped proteins (Exact by default, optional probabilistic Accurate).\n\n"
        <<"Usage: "<<exe<<" [options] INPUT.fa[.gz] NEW_OUTPUT\n\n"
        <<"  -t N                 Threads, 0 to 256 (default 0 = available CPUs up to 256)\n"
        <<"  --auto               Choose a guide-tree backend (default)\n"
        <<"  --accurate           Probabilistic alignment, <=512 distinct rows. --gpu requests CUDA consistency.\n"
        <<"  --accurate-blocks    Experimental posterior subtrees and exact profile merges\n"
        <<"  --consistency N      Accurate consistency iterations, 0..2 (default 2)\n"
        <<"  --full-refine        Accurate with no early stopping, up to 100 partitions\n"
        <<"  --cpu                Use a CPU tree\n"
        <<"  --gpu                Require a GPU tree (CUDA build)\n"
        <<"  --gzip               Write gzip FASTA (automatic for .gz output)\n"
        <<"  -                    As NEW_OUTPUT, write to standard output\n"
        <<"  --tree               Write only Newick, with unique rows and simple labels\n"
        <<"  --no-refine          Skip refinement, which can change the alignment\n"
        <<"  --trace-limit BYTES  Threshold for full traceback, default 16777216\n"
        <<"  --scalar             Disable SIMD profile DP only\n"
#ifdef EXACT_WAVE
        <<"  --wave-min CELLS     Try experimental GPU DP (requires --gpu)\n"
#endif
        <<"  -h, --help           Show this help\n"
        <<"  --version            Show version and build type\n\n"
        <<"Use unique FASTA labels and a new output path. Diagnostics go to stderr.\n";
}
size_t number(const string &flag,const string &arg){
    size_t n=0;
    const char* end=arg.data()+arg.size();
    auto [p,ec]=from_chars(arg.data(),end,n);
    if(ec!=errc{} || p!=end) throw runtime_error(flag+" requires a nonnegative integer");
    return n;
}
int available_threads(){
    unsigned count=0;
#ifdef __linux__
    cpu_set_t cpus;
    if(sched_getaffinity(0,sizeof(cpus),&cpus)==0) count=CPU_COUNT(&cpus);
#endif
    if(!count) count=std::thread::hardware_concurrency();
    return int(std::clamp(count,1u,256u));
}
int go(int argc,char **argv){
    double start=now();
    int threads=0;
    size_t limit=16ull<<20;
    bool gpu=false,off=false,treeOnly=false,automatic=true;
    bool gzip=false,deviceSet=false,options=true;
    bool accurate=false,full=false,setCons=false,blocks=false;
    size_t rounds=2;
    vector<string> files;
    for(int i=1;i<argc;i++){
        string x=argv[i];
        if(!options){files.push_back(x);continue;}
        if(x=="--"){options=false;continue;}
        if(x=="-h" || x=="--help"){help(argv[0]);return 0;}
        if(x=="--version"){cout<<version<<'\n';return 0;}
        auto value=[&](){
            if(i+1>=argc) throw runtime_error("missing value for "+x);
            return number(x,argv[++i]);
        };
        if(x=="-t"){
            const auto count=value();
            require(count<=256,"-t must be between 0 and 256");
            threads=int(count);
        } else if(x=="--gpu" || x=="--cpu" || x=="--auto"){
            require(!deviceSet,"choose only one of --auto, --cpu and --gpu");
            deviceSet=true;
            gpu=x=="--gpu";
            automatic=x=="--auto";
        }
        else if(x=="--gzip") gzip=true;
        else if(x=="--accurate") accurate=true;
        else if(x=="--accurate-blocks") blocks=true;
        else if(x=="--consistency"){setCons=true;rounds=value();require(rounds<=2,"--consistency needs 0, 1 or 2");}
        else if(x=="--full-refine") full=true;
        else if(x=="--scalar") vectorize=false;
#ifdef EXACT_WAVE
        else if(x=="--wave-min") wave_min=value();
#endif
        else if(x=="--no-refine") off=true;
        else if(x=="--tree") treeOnly=true;
        else if(x=="--trace-limit") limit=value();
        else if((x=="-" && files.size()==1) || (!x.empty() && x.front()!='-')) files.push_back(x);
        else throw runtime_error("unknown option: "+x);
    }
    require(files.size()==2,"expected INPUT and NEW_OUTPUT. Run with --help for usage");
    if(!threads) threads=available_threads();
    require(accurate || (!setCons && !full),"--consistency and --full-refine require --accurate");
    require(!blocks || (!accurate && !treeOnly && wave_min==SIZE_MAX),"conflicting block mode options");
    require(!accurate || (!treeOnly && vectorize && limit==(16ull<<20) && wave_min==SIZE_MAX && !(full&&off) && (!gpu || rounds>0)),
            "Incompatible Accurate option (tree, Exact DP flags, GPU without consistency or conflicting refinement flags)");
#ifndef EXACT_CUDA
    require(!gpu,"--gpu requires a CUDA build. Run make gpu and use warpmsa-gpu");
#endif
    gzip=gzip || files[1].ends_with(".gz");
    require(!treeOnly || !gzip,"tree export requires a plain Newick filename");
    require(gpu || wave_min==SIZE_MAX,"wave DP requires --gpu");
    // Fail early for existing paths. Output still uses exclusive creation at write time.
    require(files[1]=="-" || !filesystem::exists(filesystem::symlink_status(native_path(files[1]))),"output already exists");
#ifdef _OPENMP
    omp_set_dynamic(0);
#endif
    cerr<<fixed<<setprecision(7);
    Input data(files[0]);
    double loaded=now();
    data.group();
    if(treeOnly){
        require(data.names.size()==data.repr.size(),"export requires unique input sequences");
        unordered_set<string_view> seen;
        for(const auto& name:data.names){
            require(name.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-")==string::npos,
                    "Newick labels must contain only letters, digits, dots, underscores or hyphens");
            require(seen.insert(name).second,"Newick export requires unique labels");
        }
    }
    int n=int(data.upper.size());
    if(accurate){
        Plan plan(Tree(size_t(n-1)));
        plan.width=warp_prob::align(data.upper,threads,int(rounds),off?0:100,full,plan.positions,gpu);
        const auto aligned=now();
        Output out(files[1]);emit(out,plan,data,threads,gzip);
        const auto end=now();
        cerr<<"threads="<<threads<<" load_s="<<loaded-start<<" output_s="<<end-aligned<<" total_s="<<end-start<<'\n';
        return 0;
    }
    const double predispatch=now();
    const bool do_refine=!off && n>=2 && n<=1000 && !treeOnly;
    Shape shape{data.upper.size(),data.upper.front().size(),0,0};
    for(const auto& seq:data.upper){
        shape.letters+=seq.size();
        shape.words+=(seq.size()+63)/64;
    }
#ifdef WARPMSA_PANEL
    constexpr bool panelISA=true;
#else
    constexpr bool panelISA=false;
#endif
    const bool prefer=prefer_device(shape,panelISA);
#ifdef EXACT_CUDA
    if(automatic) gpu=prefer && cuda_available();
#endif
    cerr<<"letters="<<shape.letters<<" words="<<shape.words<<" longest="<<shape.longest
        <<" prefer_gpu="<<prefer<<" estimated_gword="<<double(shape.estimate()/1.e9L)<<' ';
    cerr<<"dispatch="<<(automatic?"auto":"fixed")<<" refine="<<do_refine<<'\n';
    require(!gpu || n>1,"GPU requested for a single distinct sequence");
    double grouped=now();
    Tree t=build_tree(data.upper,threads,gpu);
    double built=now();
    cerr<<"backend="<<(gpu?"gpu":"cpu")<<" threads="<<threads<<" load_s="<<loaded-start
        <<" group_s="<<predispatch-loaded<<" dispatch_s="<<grouped-predispatch<<" tree_s="<<built-grouped<<'\n';
    if(treeOnly){
        vector<string> names;
        for(int i:data.repr) names.push_back(data.names[i]);
        Output out(files[1]); out.put(export_tree(t,names)); out.finish(); return 0;
    }
    Plan plan(std::move(t));
    if(blocks) block_paths(data,plan.tree,plan.paths,threads,off);
    plan.run(data,threads,limit);
    double merged=now();
    plan.project(data);
    double projected=now();
    if(do_refine) refine(plan.positions,plan.width,data.encoded,data.names,data.repr,
                         make_scoring(int(data.raw.size())),threads,limit);
    double refined=now();
    Output out(files[1]); emit(out,plan,data,threads,gzip);
    double done=now();
    cerr<<"width="<<plan.width<<" merge_s="<<merged-built<<" project_s="<<projected-merged
        <<" refine_s="<<refined-projected<<" output_s="<<done-refined<<" total_s="<<done-start<<'\n';
    return 0;
}
} // namespace exact
#ifdef _WIN32
int wmain(int argc,wchar_t** argv){
    try{
        std::vector<std::string> utf8(argc);
        std::vector<char*> args(argc);
        for(int i=0;i<argc;i++){
            auto s=std::filesystem::path(argv[i]).u8string();
            utf8[i].assign(reinterpret_cast<const char*>(s.data()),s.size());
            args[i]=utf8[i].data();
        }
        return exact::go(argc,args.data());
    }
#else
int main(int argc,char** argv){
    try{return exact::go(argc,argv);}
#endif
    catch(const std::exception& e){std::cerr<<"error: "<<e.what()<<'\n';return 2;}
}
