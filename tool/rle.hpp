#pragma once
#include "graph.hpp"

namespace rw {
struct LocalQuality {
    Bank values;
    vector<u32> ids;
    const u8* data(u32 rid) const {
        return ids[rid]==UINT32_MAX?nullptr:values.data(ids[rid]);
    }
    void retain(const vector<u32>& selected) {
        vector<u32> rows,kept;kept.reserve(selected.size());
        for(auto rid:selected) {
            u32 x=ids[rid];
            kept.push_back(x==UINT32_MAX?UINT32_MAX:u32(rows.size()));
            if(x!=UINT32_MAX)rows.push_back(x);
        }
        values.retain_sorted(rows);ids=std::move(kept);
    }
};
inline void compress_runs(const Bank& raw,u32 id,vector<u8>& seq,vector<u16>* lengths) {
    const auto* packed=raw.data(id); int last=-1;
    seq.clear();
    if (lengths) lengths->clear();
    for (u32 i=0;i<raw.reads[id].len;++i) {
        int b=Bank::get(packed,i);
        if (b!=last) {
            seq.push_back(b);
            if (lengths) lengths->push_back(1);
            last=b;
        } else if (lengths && lengths->back()!=65535) ++lengths->back();
    }
}
inline u8 read_weight(float phred) {
    return 1+(phred>=12)+(phred>=16)+(phred>=22);
}
inline void run_weights(const LocalQuality& quality,u32 rid,const vector<u16>& lengths,vector<u8>& weights) {
    weights.clear();const u8* q=quality.data(rid);if(!q)return;
    weights.reserve(lengths.size());size_t p=0;
    for(u16 n:lengths) {
        unsigned sum=0;for(unsigned j=0;j<n;++j)sum+=Bank::get(q,p++);
        weights.push_back(1+(sum+n/2)/n);
    }
}
struct RunVotes {
    u8 n=0,bins[10]{};
    u16 tail_sum=0;
    void vote(u16 len,int weight=1) {
        if (n>=200) return;
        int add=std::min<int>(weight,200-n);
        n+=add;bins[std::min<int>(len,10)-1]+=add;
        if (len>=10) tail_sum+=std::min<u16>(len,150)*add;
    }
    int length() const {
        if (!n) return 1;
        int c=0;
        for (int i=0;i<9;++i) {
            c+=bins[i];
            if (c*100>=n*(i<3?50:54)) return i+1;
        }
        return bins[9]?(tail_sum+bins[9]/2)/bins[9]:9;
    }
};
} // namespace rw
