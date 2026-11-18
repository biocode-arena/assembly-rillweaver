#pragma once
#include "threading.hpp"
#include "finish_long.hpp"
#include "pileup.hpp"
#include "containment.hpp"
#include "long_witness.hpp"
#include "long_links.hpp"

namespace rw {
struct LongData {
    Bank raw,compressed;
    LocalQuality local;
    vector<u32> source_ids;
    string short_input;
};
struct PackedFragment { vector<u8> data,confidence;u32 length;float quality; };
inline void load_long_file(const string& path,LongData& data) {
    static const auto confidence=[] {
        std::array<u8,256> bins{};
        for(int i=0;i<256;++i)bins[i]=read_weight(i-33)-1;
        return bins;
    }();
    using Record=std::pair<string,string>;
    Input in(path);
    auto read_batch=[&] {
        vector<Record> batch;size_t length=0;
        while(length<(20<<20)) {
            Record r;
            if(!in.next(r.first,r.second))break;
            length+=r.first.size();batch.emplace_back(std::move(r));
        }
        return batch;
    };
    int nt=omp_get_max_threads();
    std::future<vector<Record>> ahead;
    if(nt>1)ahead=std::async(std::launch::async,read_batch);
    while(true) {
        vector<Record> batch=nt>1?ahead.get():read_batch();
        if(batch.empty())break;
        if(nt>1)ahead=std::async(std::launch::async,read_batch);
        vector<vector<PackedFragment>> encoded(batch.size());
        #pragma omp parallel for num_threads(std::max(1,nt-1)) schedule(dynamic,8)
        for(size_t i=0;i<batch.size();++i) {
            const auto& s=batch[i].first;const auto& q=batch[i].second;
            for(size_t pos=0;pos<s.size();) {
                while(pos<s.size() && base_code[(u8)s[pos]]>3)++pos;
                size_t end=pos;
                while(end<s.size() && base_code[(u8)s[end]]<4 && end-pos<(1u<<23))++end;
                size_t n=end-pos;
                if(n>=80) {
                    PackedFragment f;f.length=n;f.data.resize((n+3)/4);
                    f.confidence.resize(f.data.size());
                    u8 common=confidence[(u8)q[pos]]*85;bool varied=false;
                    size_t t=0;
                    for(;t+4<=n;t+=4) {
                        const char* p=s.data()+pos+t;
                        f.data[t/4]=base_code[(u8)p[0]] | (base_code[(u8)p[1]]<<2) |
                                    (base_code[(u8)p[2]]<<4) | (base_code[(u8)p[3]]<<6);
                        const auto* qs=(const u8*)q.data()+pos+t;
                        u8 code=confidence[qs[0]]|(confidence[qs[1]]<<2)|(confidence[qs[2]]<<4)|(confidence[qs[3]]<<6);
                        f.confidence[t/4]=code;varied|=code!=common;
                    }
                    for(;t<n;++t) {
                        f.data[t/4]|=base_code[(u8)s[pos+t]]<<(2*(t&3));
                        u8 code=confidence[(u8)q[pos+t]];
                        f.confidence[t/4]|=code<<(2*(t&3));varied|=code!=(common&3);
                    }
                    if(!varied)f.confidence.clear();
                    float sum=0;
                    for(size_t b=pos;b<end;b+=8)sum+=error_probability[(u8)q[b]];
                    f.quality=-10.f*std::log10(sum/((n+7)/8));
                    encoded[i].emplace_back(std::move(f));
                }
                pos=end;
                if(n==(1u<<23) && end<s.size() && base_code[(u8)s[end]]<4)pos-=1024;
            }
        }
        for(const auto& v:encoded)for(const auto& f:v) {
            data.raw.add_packed(f.data.data(),f.length,f.quality);
            if(f.confidence.empty())data.local.ids.push_back(UINT32_MAX);
            else {
                data.local.ids.push_back(data.local.values.size());
                data.local.values.add_packed(f.confidence.data(),f.length,f.quality);
            }
        }
        if(!data.raw.size())for(const auto& record:batch)retain_longest_run(record.first,data.short_input);
    }
}
inline void depth_seeds(const Bank& raw,u32 id,vector<u32>& seeds) {
    const u8* data=raw.data(id); u64 f=0,r=0;
    constexpr int k=19; constexpr u64 mask=(u64(1)<<(2*k))-1;
    int last=-1,len=0;
    seeds.clear();
    for (u32 p=0;p<raw.reads[id].len;++p) {
        int b=Bank::get(data,p); if (b==last) continue;
        last=b; f=((f<<2)|b)&mask; r=(r>>2)|(u64(b^3)<<(2*k-2));
        if (++len<k) continue;
        u64 h=mix(std::min(f,r));
        if (!(h&31)) seeds.push_back((h>>5)&((1<<24)-1));
    }
}
inline void normalize(LongData& data) {
    auto& raw=data.raw;
    vector<u32> order(raw.size()); std::iota(order.begin(),order.end(),0);
    vector<float> score(raw.size());
    for (u32 i=0;i<raw.size();++i) {
        score[i]=raw.reads[i].quality+1.8f*std::min(6.0f,std::log2(std::max(1.0f,raw.reads[i].len/700.0f)));
    }
    std::sort(order.begin(),order.end(),[&](u32 a,u32 b){return score[a]==score[b]?a<b:score[a]>score[b];});
    vector<u8> counts(1<<24);
    constexpr int cap=48;
    for (size_t start=0;start<order.size();) {
        size_t end=start; u64 length=0;
        do { length+=raw.reads[order[end++]].len; } while (end<order.size() && length<(20<<20));
        vector<vector<u32>> seeds(end-start);
        #pragma omp parallel for schedule(dynamic,8)
        for (size_t t=start;t<end;++t) depth_seeds(raw,order[t],seeds[t-start]);
        for (size_t t=start;t<end;++t) {
            auto& x=seeds[t-start]; int high=0,low_block=0,block_high=0;
            for (size_t i=0;i<x.size();++i) {
                bool full=counts[x[i]]>=cap;
                high+=full; block_high+=full;
                if ((i&63)==63) { if (block_high<10) ++low_block; block_high=0; }
            }
            float q=raw.reads[order[t]].quality;
            float error=q>2?std::pow(10.f,-0.1f*q):.035f;
            float fraction=std::clamp(.62f*std::pow(1.f-.64f*error,19.f),.22f,.50f);
            if (high>=3 && high>=fraction*x.size() && !low_block) continue;
            data.source_ids.push_back(order[t]);
            for (u32 j:x) if (counts[j]<255) ++counts[j];
        }
        start=end;
    }
    // Restore acquisition order for locality when accessing packed molecules.
    std::sort(data.source_ids.begin(),data.source_ids.end());
    data.local.retain(data.source_ids);
    raw.retain_sorted(data.source_ids);
    for (size_t start=0;start<data.source_ids.size();) {
        size_t end=start; u64 length=0;
        do { length+=raw.reads[data.source_ids[end++]].len; } while (end<data.source_ids.size() && length<(16<<20));
        vector<string> strings(end-start);
        #pragma omp parallel
        {
            vector<u8> seq;
            #pragma omp for schedule(dynamic,8)
            for (size_t t=start;t<end;++t) {
                compress_runs(raw,data.source_ids[t],seq,nullptr);
                auto& s=strings[t-start]; s.resize(seq.size());
                for (size_t i=0;i<seq.size();++i) s[i]=letters[seq[i]];
            }
        }
        for (const auto& s:strings) data.compressed.add(s);
        start=end;
    }
    report("Selected "+std::to_string(data.source_ids.size())+" long reads, "+
        std::to_string(data.compressed.bases)+" homopolymer-compressed bases");
}

struct ProfileLocation { u32 off=0; u8 lo=255,hi=0; };
struct RunObservation { u32 off,rid,pos; u8 n,rev,weight; };
inline void polish_runs(const LongData& data,vector<Unitig>& u,int graph_k) {
    constexpr int k=25,w=13;
    Table<ProfileLocation> index;
    auto intervals=[&](const string& s,auto emit) {
        vector<u8> seq(s.size());
        for (size_t i=0;i<s.size();++i) seq[i]=base_code[(u8)s[i]];
        vector<u32> loc; vector<Seed> anchors;
        sequence_seeds(seq,k,w,loc,anchors);
        for (size_t i=0;i<loc.size();++i) {
            int p=loc[i];
            int left=i?int((loc[i-1]+p+k)/2):p;
            int right=i+1<loc.size()?int((p+loc[i+1]+k)/2):p+k;
            int lo=left-p,hi=right-p;
            if (anchors[i].rev) { lo=k-(right-p); hi=k-(left-p); }
            emit(anchors[i],lo,hi);
        }
    };
    for (auto& e:u) {
        if (e.circular && e.seq.size()>=size_t(graph_k)) e.seq.resize(e.seq.size()-graph_k);
        e.circular=false;
        if (e.seq.size()<105) { e.seq.clear(); continue; }
        intervals(e.seq,[&](const Seed& a,int lo,int hi) {
            auto& entry=index.get(a.key);
            entry.lo=std::min<int>(entry.lo,lo); entry.hi=std::max<int>(entry.hi,hi);
        });
    }
    u64 total=0;
    index.each_mut([&](u64,ProfileLocation& e){
        if (total>UINT32_MAX) throw std::runtime_error("Consensus profile too large");
        e.off=total; total+=e.hi-e.lo;
    });
    vector<RunVotes> profile(total);
    int nt=omp_get_max_threads();
    vector<vector<vector<RunObservation>>> bags(nt,vector<vector<RunObservation>>(partitions));
    for (size_t start=0;start<data.source_ids.size();) {
        size_t end=start; u64 len=0;
        do { len+=data.compressed.reads[end++].len; } while (end<data.source_ids.size() && len<(16<<20));
        vector<vector<u16>> lengths(end-start);
        vector<vector<u8>> weights(end-start);
        #pragma omp parallel
        {
            vector<u8> seq; vector<u32> loc; vector<Seed> list;
            auto& local=bags[omp_get_thread_num()];
            #pragma omp for schedule(static)
            for (size_t t=start;t<end;++t) {
                compress_runs(data.raw,data.source_ids[t],seq,&lengths[t-start]);
                run_weights(data.local,data.source_ids[t],lengths[t-start],weights[t-start]);
                sequence_seeds(seq,k,w,loc,list);
                for (const auto& a:list) {
                    const auto* e=index.find(a.key);
                    if (!e) continue;
                    u32 pos=a.pos+(a.rev?k-1-e->lo:e->lo);
                    u8 wt=read_weight(data.raw.reads[data.source_ids[t]].quality);
                    local[a.key>>56].push_back({e->off,(u32)(t-start),pos,u8(e->hi-e->lo),u8(a.rev),wt});
                }
            }
        }
        #pragma omp parallel for schedule(dynamic,1)
        for (int s=0;s<partitions;++s) {
            for (auto& bag:bags) {
                for (const auto& v:bag[s]) {
                    const u16* l=lengths[v.rid].data()+v.pos;
                    auto* p=profile.data()+v.off;
                    auto& quality=weights[v.rid];
                    for(int i=0;i<v.n;++i) {
                        int d=v.rev?-i:i;
                        p[i].vote(l[d],quality.empty()?v.weight:quality[v.pos+d]);
                    }
                }
                bag[s].clear();
            }
        }
        start=end;
    }
    #pragma omp parallel for schedule(dynamic,16)
    for (size_t t=0;t<u.size();++t) {
        auto& s=u[t].seq;
        if (s.empty()) continue;
        string expanded; expanded.reserve(s.size()*3/2);size_t cursor=0;
        intervals(s,[&](const Seed& a,int lo,int hi) {
            const auto* entry=index.find(a.key);
            size_t left=a.pos+(a.rev?k-hi:lo);
            if(cursor<left)expanded.append(s,cursor,left-cursor);
            cursor=left+hi-lo;
            for (int i=0;i<hi-lo;++i) {
                int j=a.rev?hi-1-i:lo+i;
                int n=profile[entry->off+j-entry->lo].length();
                expanded.append(n,s[a.pos+(a.rev?k-1-j:j)]);
            }
        });
        if(cursor<s.size())expanded.append(s,cursor,s.size()-cursor);
        s=std::move(expanded);
    }
    report("Called run lengths from "+std::to_string(total)+" context positions");
}
inline vector<Unitig> long_graph(const vector<Sample>& samples,Params& par) {
    LongData data;
    for (const auto& s:samples) if (s.tech!="illumina") {
        for (const auto& file:s.files) {
            load_long_file(file,data);
        }
    }
    if(!data.raw.size()) {
        if(data.short_input.empty())return {};
        Unitig e;e.seq=std::move(data.short_input);return {std::move(e)};
    }
    report("Loaded "+std::to_string(data.raw.size())+" long reads, "+std::to_string(data.raw.bases)+" bases");
    normalize(data);
    par.long_reads=true;par.k=33;par.w=13;par.minimum=2;par.tip=340;par.bubble=400;
    u32 original=data.compressed.size();
    auto u=graph(data.compressed,par,original);
    Bank corrected;
    vector<Unitig> backup;
    for(int k:{141,501}) {
        if(corrected.size()) {corrected.truncate(original);corrected=correct_paths(corrected,u);}
        else corrected=correct_paths(data.compressed,u);
        par.k=k;par.w=k<200?31:43;par.tip=std::max(500,2*k);par.bubble=std::max(560,2*k);
        for(const auto& e:u)if(e.seq.size()>=size_t(k+par.w))corrected.add(e.seq);
        if(k==501)backup=std::move(u);
        else vector<Unitig>().swap(u);
        u=graph(corrected,par,original);
    }
    span_repeats(u,par.k,corrected,original);
    trim_shared(u,par.k,385);
    bridge_long_paths(u,corrected,data.raw,data.source_ids);
    drop_contained(u,true);
    recover_long(u,corrected,data.raw,data.source_ids,&backup);
    corrected=Bank();
    validate_long(u,data.compressed);
    polish_runs(data,u,par.k);
    polish_sparse(u,data.raw,data.compressed,data.source_ids,data.local);
    if(std::none_of(u.begin(),u.end(),[](const auto& e){return !e.seq.empty();})) {
        Unitig e;e.seq=longest_read(data.raw);u.clear();u.emplace_back(std::move(e));
    }
    return u;
}
} // namespace rw
