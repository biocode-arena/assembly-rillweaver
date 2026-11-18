#pragma once
#include "witness.hpp"

namespace rw {
// Use lower-k paths to recover intervals absent from the longer-context draft.
// A cluster of shared words delimits an already represented interval in either orientation.
inline vector<Unitig> supplemental_paths(vector<Unitig>& candidates,const vector<Unitig>& draft) {
    constexpr int k=23,w=11,min_novel=285;
    Table<u8> known;
    vector<u8> seq;vector<u32> pos;vector<Seed> seeds;
    auto sample=[&](const string& s) {
        seq.resize(s.size());for(size_t i=0;i<s.size();++i)seq[i]=base_code[(u8)s[i]];
        sequence_seeds(seq,k,w,pos,seeds);
    };
    auto index=[&](const string& s) {sample(s);for(auto a:seeds)known.get(a.key)=1;};
    for(const auto& e:draft)if(e.seq.size()>=475)index(e.seq);
    std::sort(candidates.begin(),candidates.end(),[](const auto& a,const auto& b) {
        if(a.seq.size()!=b.seq.size())return a.seq.size()>b.seq.size();
        return a.depth>b.depth;
    });
    vector<Unitig> extras;
    for(const auto& e:candidates) {
        const auto& s=e.seq;int n=s.size();if(n<360)break;
        if(e.depth<1.4 && n<750)continue;
        sample(s);int left=0,first=-1,last=-1,hits=0;
        vector<std::pair<int,int>> gaps;
        auto close=[&] {
            if(hits<3 || last-first<10)return;
            if(first-left>=min_novel)gaps.emplace_back(left,first);
            left=last+k;
        };
        for(auto a:seeds)if(known.find(a.key)) {
            if(first<0 || int(a.pos)-last>100){close();first=a.pos;hits=0;}
            last=a.pos;++hits;
        }
        close();if(n-left>=min_novel)gaps.emplace_back(left,n);
        for(auto g:gaps) {
            int begin=std::max(0,g.first-24),end=std::min(n,g.second+24);
            if(end-begin<340)continue;
            Unitig u;u.a=extras.size()*4;u.b=u.a+2;u.depth=e.depth;
            u.seq=s.substr(begin,end-begin);index(u.seq);extras.emplace_back(std::move(u));
        }
    }
    return extras;
}
}
