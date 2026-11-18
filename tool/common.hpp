#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>
#include <omp.h>

namespace rw {
using std::string;
using std::vector;
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;

extern "C" {
struct gzFile_s;
using gzFile = gzFile_s*;
gzFile gzopen(const char*, const char*);
int gzbuffer(gzFile, unsigned);
int gzread(gzFile, void*, unsigned);
int gzclose(gzFile);
const char* gzerror(gzFile, int*);
}

inline const auto started = std::chrono::steady_clock::now();
inline void report(const string& s) {
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    std::fprintf(stderr, "[%.2fs] %s\n", sec, s.c_str());
}
inline u64 mix(u64 x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
inline constexpr char letters[] = "ACGT";
inline const std::array<u8,256> base_code = []{
    std::array<u8,256> t{}; t.fill(4);
    for (int i=0;i<4;++i) t[(u8)letters[i]] = t[(u8)(letters[i]+32)] = i;
    return t;
}();
inline string reverse_complement(const string& s) {
    string out(s.size(),'N');
    for (size_t i=0;i<s.size();i++) {
        u8 b=base_code[(u8)s[i]];
        if (b<4) out[s.size()-1-i]=letters[b^3];
    }
    return out;
}

class Input {
    gzFile f;
    vector<char> buf;
    size_t idx=0, end=0;
    bool line(string& out) {
        out.clear();
        while (true) {
            if (idx==end) {
                int n=gzread(f,buf.data(),buf.size());
                if (n<0) { int err; throw std::runtime_error(gzerror(f,&err)); }
                if (!n) return !out.empty();
                end=n; idx=0;
            }
            const char* start=buf.data()+idx;
            const char* e=(const char*)std::memchr(start,'\n',end-idx);
            size_t len=e?size_t(e-start):end-idx;
            out.append(start,len); idx+=len;
            if (e) { idx++; if (!out.empty() && out.back()=='\r') out.pop_back(); return true; }
        }
    }
    string tmp;
public:
    explicit Input(const string& path): f(gzopen(path.c_str(),"rb")),buf(1<<18) {
        if (!f) throw std::runtime_error("Cannot open "+path);
        gzbuffer(f,1<<18);
    }
    ~Input() { gzclose(f); }
    bool next(string& seq, string& qual) {
        do { if (!line(tmp)) return false; } while (tmp.empty());
        if (tmp.front()!='@' || !line(seq)) throw std::runtime_error("Invalid FASTQ header");
        do {
            if (!line(tmp)) throw std::runtime_error("Missing FASTQ separator");
            if (!tmp.empty() && tmp.front()=='+') break;
            seq+=tmp;
        } while (true);
        if (!line(qual)) throw std::runtime_error("Missing FASTQ quality");
        while (qual.size()<seq.size()) {
            if (!line(tmp)) throw std::runtime_error("Truncated FASTQ quality");
            qual+=tmp;
        }
        if (qual.size()!=seq.size()) throw std::runtime_error("FASTQ sequence and quality lengths differ");
        return true;
    }
};
struct Sample { string tech; vector<string> files; };
struct Mate { u32 first,second; };
inline vector<Sample> read_manifest(const string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open manifest "+path);
    vector<Sample> samples;
    string line;
    std::getline(in,line);
    while (std::getline(in,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (line.empty()) continue;
        auto tab=line.find('\t'), tab2=line.find('\t',tab+1);
        if (tab==string::npos || tab2==string::npos) throw std::runtime_error("Expected three manifest columns");
        Sample s{line.substr(tab+1,tab2-tab-1),{}};
        if (s.tech!="illumina" && s.tech!="ont" && s.tech!="hifi") throw std::runtime_error("Unknown technology "+s.tech);
        for (size_t pos=tab2+1;pos<line.size();) {
            auto comma=line.find(',',pos);
            s.files.push_back((std::filesystem::path(path).parent_path()/line.substr(pos,comma-pos)).string());
            if (comma==string::npos) break;
            pos=comma+1;
        }
        if (s.files.empty()) throw std::runtime_error("Missing reads in manifest");
        samples.push_back(std::move(s));
    }
    return samples;
}

// Each read lies within one block; a packed slice can be accessed without unpacking its neighbors.
class Bank {
    static constexpr u64 block_size=1<<22;
    vector<std::unique_ptr<u8[]>> blocks,qual_blocks;
    bool keep_quality;
    u64 used=block_size;
public:
    struct Read { u64 off; u32 len; float quality; };
    vector<Read> reads;
    u64 bases=0;
    explicit Bank(bool qualities=false):keep_quality(qualities) {}
    size_t size() const { return reads.size(); }
    void add(std::string_view seq,float qual=0,const char* qs=nullptr) {
        u64 n=(seq.size()+3)/4;
        if (!n) return;
        if (n>block_size) {
            for (size_t p=0;p<seq.size();) {
                size_t len=std::min<size_t>(block_size*2,seq.size()-p);
                add(seq.substr(p,len),qual,qs?qs+p:nullptr);
                if (p+len==seq.size()) break;
                p+=len-2048;
            }
            return;
        }
        u8* dst=allocate(seq.size(),qual);
        for (size_t i=0;i<seq.size();i+=4) {
            unsigned v=base_code[(u8)seq[i]];
            if (i+1<seq.size()) v|=base_code[(u8)seq[i+1]]<<2;
            if (i+2<seq.size()) v|=base_code[(u8)seq[i+2]]<<4;
            if (i+3<seq.size()) v|=base_code[(u8)seq[i+3]]<<6;
            *dst++=v;
        }
        if (keep_quality) {
            auto* q=qual_blocks.back().get()+(reads.back().off%block_size);
            for (size_t i=0;i<seq.size();i+=4) {
                u8 v=0;
                for (size_t j=0;j<std::min<size_t>(4,seq.size()-i);++j) {
                    int phred=qs?qs[i+j]-33:40;
                    v|=((phred>=12)+(phred>=21)+(phred>=30))<<(2*j);
                }
                *q++=v;
            }
        }
    }
    void add_packed(const u8* packed,u32 length,float quality) {
        if (!length) return;
        auto* dest=allocate(length,quality);
        std::memcpy(dest,packed,(length+3)/4);
        if (keep_quality) std::memset(qual_blocks.back().get()+reads.back().off%block_size,255,(length+3)/4);
    }
private:
    u8* allocate(size_t length,float quality) {
        size_t n=(length+3)/4;
        if(n>block_size) throw std::runtime_error("Packed fragment exceeds block size");
        if (n+used>block_size) {
            blocks.emplace_back(new u8[block_size]);
            if (keep_quality) qual_blocks.emplace_back(new u8[block_size]);
            used=0;
        }
        u64 off=(blocks.size()-1)*block_size+used;
        u8* dst=blocks.back().get()+used;
        used+=n; bases+=length; reads.push_back({off,(u32)length,quality});
        return dst;
    }
public:
    void retain_sorted(vector<u32>& ids) {
        u64 offset=0;
        bases=0;
        for(u32 i=0;i<ids.size();++i) {
            auto record=reads[ids[i]];
            size_t bytes=(record.len+3)/4;
            if(offset%block_size+bytes>block_size)offset+=block_size-offset%block_size;
            auto move_slice=[&](auto& storage) {
                u8* dst=storage[offset/block_size].get()+offset%block_size;
                const u8* src=storage[record.off/block_size].get()+record.off%block_size;
                std::memmove(dst,src,bytes);
            };
            move_slice(blocks);
            if(keep_quality)move_slice(qual_blocks);
            record.off=offset;reads[i]=record;ids[i]=i;
            offset+=bytes;bases+=record.len;
        }
        reads.resize(ids.size());
        blocks.resize((offset+block_size-1)/block_size);
        if(keep_quality)qual_blocks.resize(blocks.size());
        used=offset?offset-(blocks.size()-1)*block_size:block_size;
    }
    void truncate(size_t n) {
        if (n>=size()) return;
        for (size_t i=n;i<size();++i) bases-=reads[i].len;
        reads.resize(n);
        if (!n) { blocks.clear();qual_blocks.clear();used=block_size;return; }
        auto last=reads.back();size_t block=last.off/block_size;
        blocks.resize(block+1);
        if (keep_quality) qual_blocks.resize(block+1);
        used=last.off%block_size+(last.len+3)/4;
    }
    const u8* data(u32 rid) const {
        u64 off=reads[rid].off; return blocks[off/block_size].get() + off%block_size;
    }
    const u8* quality_data(u32 rid) const {
        if (!keep_quality) return nullptr;
        u64 off=reads[rid].off; return qual_blocks[off/block_size].get()+off%block_size;
    }
    static u8 get(const u8* ptr,u32 p) { return (ptr[p>>2] >> ((p&3)*2))&3; }
    void decode(u32 rid,vector<u8>& out) const {
        const auto* b=data(rid);
        out.resize(reads[rid].len);
        for (size_t i=0;i<out.size();++i) out[i]=get(b,i);
    }
    string slice(u32 rid,u32 p,u32 n,bool rev=false) const {
        string s(n,'A'); const auto* b=data(rid);
        for (u32 i=0;i<n;++i) {
            if (rev) s[n-1-i]=letters[get(b,p+i)^3];
            else s[i]=letters[get(b,p+i)];
        }
        return s;
    }
};

inline string longest_read(const Bank& b) {
    if(!b.size())return {};
    auto best=std::max_element(b.reads.begin(),b.reads.end(),[](auto a,auto c){return a.len<c.len;});
    return b.slice(best-b.reads.begin(),0,best->len);
}
inline void retain_longest_run(const string& seq,string& longest) {
    size_t start=0;
    for(size_t i=0;i<=seq.size();++i) {
        if(i<seq.size() && base_code[(u8)seq[i]]<4)continue;
        if(i-start>longest.size()) {
            longest.resize(i-start);
            for(size_t j=start;j<i;++j)longest[j-start]=letters[base_code[(u8)seq[j]]];
        }
        start=i+1;
    }
}

inline const auto error_probability=[]{
    std::array<float,256> p{};
    for (int i=0;i<256;++i) p[i]=std::pow(10.f,-std::clamp(i-33,0,60)/10.f);
    return p;
}();
inline void add_segments(Bank& bank,const string& seq,const string& qual,int minlen,bool trim) {
    size_t i=0;
    while (i<seq.size()) {
        while (i<seq.size() && base_code[(u8)seq[i]]>=4) ++i;
        size_t j=i;
        while (j<seq.size() && base_code[(u8)seq[j]]<4) ++j;
        size_t a=i,b=j;
        if (trim) {
            while (a<b && qual[a]<45) ++a;
            while (b>a && qual[b-1]<45) --b;
        }
        if (b-a>=(size_t)minlen) {
            float q=0;
            if (!trim) for (size_t x=a;x<b;x+=8) q+=error_probability[(u8)qual[x]];
            const float score=trim?0:-10.f*std::log10(q/std::max<size_t>(1,(b-a+7)/8));
            size_t p=a;
            while (p<b) {
                size_t stop=std::min(b,p+(1u<<23));
                bank.add(std::string_view(seq).substr(p,stop-p),score,qual.data()+p);
                if (stop==b) break;
                p=stop-1024;
            }
        }
        i=j;
    }
}

template<class V> class Table {
    // The upper hash bits partition the table; the lower bits select a slot.
    vector<u64> keys;
    vector<V> vals;
    size_t entries=0;
    void grow() {
        auto oldk=std::move(keys); auto oldv=std::move(vals);
        size_t n=oldk.empty()?128:oldk.size()*2;
        keys.assign(n,0); vals.resize(n); entries=0;
        for (size_t i=0;i<oldk.size();++i) if (oldk[i]) get(oldk[i])=oldv[i];
    }
public:
    V& get(u64 key) {
        if ((entries+1)*10>=keys.size()*8) grow();
        size_t mask=keys.size()-1,pos=key&mask;
        while (keys[pos] && keys[pos]!=key) pos=(pos+1)&mask;
        if (!keys[pos]) { keys[pos]=key; ++entries; }
        return vals[pos];
    }
    const V* find(u64 key) const {
        if (keys.empty()) return nullptr;
        size_t mask=keys.size()-1,pos=key&mask;
        while (keys[pos]) {
            if (keys[pos]==key) return &vals[pos];
            pos=(pos+1)&mask;
        }
        return nullptr;
    }
    V* find_mut(u64 key) {
        return const_cast<V*>(static_cast<const Table&>(*this).find(key));
    }
    template<class F> void each(F f) const {
        for (size_t i=0;i<keys.size();++i) if (keys[i]) f(keys[i],vals[i]);
    }
    template<class F> void each_mut(F f) {
        for (size_t i=0;i<keys.size();++i) if (keys[i]) f(keys[i],vals[i]);
    }
    size_t size() const { return entries; }
    void clear() { Table<V> empty; std::swap(*this,empty); }
};
} // namespace rw
