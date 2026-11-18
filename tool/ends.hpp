#pragma once
#include "graph.hpp"

namespace rw {
struct EndPartner {u32 to=UINT32_MAX;int votes=0,other=0,gap=0;string sequence;};
inline std::pair<size_t,size_t> merge_contig_ends(vector<Unitig>& u,const vector<EndPartner>& partners,const vector<u8>& ok) {
    size_t joins=0,filled=0;vector<u8> used(u.size());vector<Unitig> result;
    auto walk=[&](u32 port) {
        if(used[port/2])return;
        if(!ok[port] && !ok[port^1]) {used[port/2]=1;result.emplace_back(std::move(u[port/2]));return;}
        Unitig merged;int skip=0;u32 first=port;
        double mass=0;size_t length=0;
        while(!used[port/2]) {
            const auto& e=u[port/2];const auto& s=e.seq;size_t n=s.size()-skip;
            used[port/2]=1;mass+=e.depth*n;length+=n;
            if(port&1) {
                size_t p=merged.seq.size();merged.seq.resize(p+n);
                for(size_t j=0;j<n;++j)merged.seq[p+n-1-j]=letters[base_code[(u8)s[j]]^3];
            } else merged.seq.append(s,skip,n);
            u32 end=port^1;if(!ok[end])break;
            auto& l=partners[end];
            if(used[l.to/2]) {
                if(l.to==first) {
                    if(l.gap<0 && merged.seq.size()>size_t(-l.gap))merged.seq.resize(merged.seq.size()+l.gap);
                    else merged.seq+=l.sequence;
                    ++joins;filled+=l.sequence.size();
                }
                break;
            }
            merged.seq+=l.sequence;filled+=l.sequence.size();
            ++joins;skip=std::max(0,-l.gap);port=l.to;
        }
        merged.depth=mass/std::max<size_t>(1,length);result.emplace_back(std::move(merged));
    };
    for(u32 p=0;p<partners.size();++p)if(!ok[p])walk(p);
    for(u32 p=0;p<partners.size();p+=2)walk(p);
    u=std::move(result);return {joins,filled};
}
}
