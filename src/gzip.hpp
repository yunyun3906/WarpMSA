// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <zlib.h>
#include <streambuf>
#include <stdexcept>
#include <string>
#include <limits>
namespace exact {
// zlib detects gzip by magic and also accepts ordinary FASTA.
// gzread validates CRC and reads concatenated gzip members.
struct SequenceStream final : std::streambuf {
    gzFile file;
    char block[65536];
    explicit SequenceStream(const std::string& path):file(gzopen(path.c_str(),"rb")){
        if(!file) throw std::runtime_error("cannot open FASTA");
    }
    SequenceStream(const SequenceStream&)=delete;
    ~SequenceStream(){if(file)gzclose(file);}
    int_type underflow() override{
        int n=gzread(file,block,sizeof(block));
        if(n<=0){
            int code=0;gzerror(file,&code);
            if(n<0 || code!=Z_OK || !gzeof(file)) throw std::runtime_error("invalid or incomplete gzip/FASTA");
            return traits_type::eof();
        }
        setg(block,block,block+n);
        return traits_type::to_int_type(*block);
    }
    void close(){
        auto f=file;file=nullptr;
        if(gzclose(f)!=Z_OK)throw std::runtime_error("cannot finish input");
    }
};
// Build independent, ordered gzip members in parallel. No intermediate
// uncompressed file. RAII also covers failures while allocating the output.
inline void gzip_member(std::string& text){
    if(text.empty()) return;
    if(text.size()>(1u<<30)) throw std::length_error("gzip member too large");
    z_stream z{};
    if(deflateInit2(&z,1,Z_DEFLATED,31,8,Z_DEFAULT_STRATEGY)!=Z_OK)
        throw std::runtime_error("cannot initialize gzip compressor");
    struct End {z_stream* z; ~End(){deflateEnd(z);}} end{&z};
    std::string packed(deflateBound(&z,text.size()),'\0');
    z.next_in=reinterpret_cast<Bytef*>(text.data());
    z.avail_in=static_cast<uInt>(text.size());
    z.next_out=reinterpret_cast<Bytef*>(packed.data());
    z.avail_out=static_cast<uInt>(packed.size());
    if(deflate(&z,Z_FINISH)!=Z_STREAM_END || z.avail_in)
        throw std::runtime_error("gzip compression failed");
    packed.resize(z.total_out);
    text.swap(packed);
}
}
