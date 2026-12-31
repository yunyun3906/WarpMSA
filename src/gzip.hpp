// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <zlib.h>
#include <streambuf>
#include <stdexcept>
#include <string>
#include <limits>
#include <filesystem>
#include <fstream>
namespace exact {
inline std::filesystem::path native_path(const std::string& text) {
#ifdef _WIN32
    return std::filesystem::path(std::u8string(text.begin(),text.end()));
#else
    return std::filesystem::path(text);
#endif
}
// Check for Z_STREAM_END on every member. Some gzread versions can
// return the full payload even if the final CRC or size was truncated.
struct SequenceStream final : std::streambuf {
    std::ifstream file;
    z_stream z{};
    bool compressed=false,complete=false;
    unsigned char input[32768];
    char block[32768];
    void fill(){
        if(z.avail_in || file.eof()) return;
        file.read(reinterpret_cast<char*>(input),sizeof(input));
        if(file.bad() || (file.fail() && !file.eof())) throw std::runtime_error("input read failed");
        z.next_in=input;
        z.avail_in=static_cast<uInt>(file.gcount());
    }
    explicit SequenceStream(const std::string& path)
        :file(native_path(path),std::ios::binary){
        if(!file) throw std::runtime_error("cannot open FASTA");
        fill();
        compressed=z.avail_in>=2 && input[0]==0x1f && input[1]==0x8b;
        if(compressed && inflateInit2(&z,31)!=Z_OK)
            throw std::runtime_error("cannot initialize gzip reader");
    }
    SequenceStream(const SequenceStream&)=delete;
    ~SequenceStream(){if(compressed) inflateEnd(&z);}
    int_type underflow() override{
        if(!compressed){
            fill();
            if(!z.avail_in) return traits_type::eof();
            auto p=reinterpret_cast<char*>(input);
            setg(p,p,p+z.avail_in);
            z.avail_in=0;
            return traits_type::to_int_type(*p);
        }
        for(;;){
            fill();
            if(complete){
                if(!z.avail_in) return traits_type::eof();
                if(inflateReset(&z)!=Z_OK) throw std::runtime_error("cannot restart gzip reader");
                complete=false;
            }
            z.next_out=reinterpret_cast<Bytef*>(block);
            z.avail_out=sizeof(block);
            const int rc=inflate(&z,Z_NO_FLUSH);
            if(rc!=Z_OK && rc!=Z_STREAM_END) throw std::runtime_error("invalid or incomplete gzip/FASTA");
            complete=rc==Z_STREAM_END;
            if(z.avail_out==sizeof(block)) continue;
            setg(block,block,block+sizeof(block)-z.avail_out);
            return traits_type::to_int_type(*block);
        }
    }
    void close(){
        if(compressed && !complete) throw std::runtime_error("incomplete gzip member");
        file.clear();
        file.close();
        if(file.fail()) throw std::runtime_error("cannot close input");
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
