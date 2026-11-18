#pragma once
#include "threading.hpp"

namespace rw {
struct MoleculeBlock {
    u32 oriented;
    int q0,q1,t0,t1;
};
struct Span {
    u32 target;
    int begin,end;
    bool clip_l,clip_r;
};
inline void validate_long(vector<Unitig>& units,const Bank& compressed) {
    constexpr int k=21,w=11,bin=64;
    TargetIndex index(units,k,w,700);
    vector<vector<Span>> worker(omp_get_max_threads());
    #pragma omp parallel
    {
        vector<u8> seq;vector<u32> loc;vector<Seed> seeds;vector<AnchorHit> hit;
        vector<MoleculeBlock> blocks,merged;auto& spans=worker[omp_get_thread_num()];
        #pragma omp for schedule(dynamic,16)
        for(u32 rid=0;rid<compressed.size();++rid) {
            compressed.decode(rid,seq);sequence_seeds(seq,k,w,loc,seeds);hit.clear();
            for(const auto& a:seeds) {
                const auto* v=index.sites.find(a.key);
                if(!v || v->oriented>=UINT32_MAX-1)continue;
                u32 strand=v->oriented^a.rev;
                u32 t=(strand&1)?units[strand/2].seq.size()-k-v->pos:v->pos;
                hit.push_back({a.pos,t,strand});
            }
            std::sort(hit.begin(),hit.end(),[](auto a,auto b) {
                return a.oriented!=b.oriented?a.oriented<b.oriented:a.read_pos<b.read_pos;
            });
            blocks.clear();merged.clear();
            for(size_t i=0;i<hit.size();) {
                size_t j=i+1;
                while(j<hit.size() && hit[j].oriented==hit[i].oriented) {
                    int dq=int(hit[j].read_pos)-hit[j-1].read_pos,dt=int(hit[j].ref_pos)-hit[j-1].ref_pos;
                    if(dt<=0 || std::max(dq,dt)>320 || std::abs(dq-dt)>std::max(8,std::max(dq,dt)/9))break;
                    ++j;
                }
                if(j-i>=3 && hit[j-1].read_pos-hit[i].read_pos>=25)
                    blocks.push_back({hit[i].oriented,int(hit[i].read_pos),int(hit[j-1].read_pos)+k,
                        int(hit[i].ref_pos),int(hit[j-1].ref_pos)+k});
                i=j;
            }
            for(auto h:blocks) {
                if(!merged.empty() && merged.back().oriented==h.oriented) {
                    auto& prev=merged.back();
                    int dq=h.q0-prev.q1,dt=h.t0-prev.t1;
                    if(std::min(dq,dt)>=-k && std::abs(dq-dt)<=std::max(14,std::max(dq,dt)/35)) {
                        prev.q1=h.q1;prev.t1=h.t1;continue;
                    }
                }
                merged.push_back(h);
            }
            for(auto h:merged)if(h.q1-h.q0>=95) {
                bool left=h.q0>=150,right=int(seq.size())-h.q1>=150;
                int len=units[h.oriented/2].seq.size(),a=h.t0,b=h.t1;
                if(h.oriented&1){a=len-h.t1;b=len-h.t0;std::swap(left,right);}
                spans.push_back({h.oriented/2,a,b,left,right});
            }
        }
    }
    vector<vector<Span>> by_contig(units.size());
    for(const auto& part:worker)for(auto s:part)by_contig[s.target].push_back(s);
    struct Evidence {
        int best=0,second=0,start_clips=0,end_clips=0,clip_to=0,clip_from=INT32_MAX;
    };
    vector<Unitig> result;size_t count=0;
    for(u32 id=0;id<units.size();++id) {
        auto& u=units[id];int n=u.seq.size(),nb=n/bin+1;
        if(by_contig[id].size()<5 || n<1050) {result.emplace_back(std::move(u));continue;}
        vector<Evidence> e(nb);
        for(const auto& s:by_contig[id]) {
            int a=s.begin/bin,b=s.end/bin;
            auto& p=e[a];
            p.second=std::max(p.second,std::min(p.best,s.end));p.best=std::max(p.best,s.end);
            if(s.clip_l && s.begin>=100) {++p.start_clips;p.clip_to=std::max(p.clip_to,s.end);}
            if(s.clip_r && n-s.end>=100) {++e[b].end_clips;e[b].clip_from=std::min(e[b].clip_from,s.begin);}
        }
        vector<int> reach(nb);
        int best=0,second=0;
        for(int i=0;i<nb;++i) {
            second=std::max({second,std::min(best,e[i].best),e[i].second});
            best=std::max(best,e[i].best);reach[i]=second;
        }
        vector<int> starts,cuts;int last=-350;
        for(int r=2;r+2<nb;++r) {
            int ins=e[r].start_clips+e[r-1].start_clips,outs=e[r].end_clips+e[r-1].end_clips;
            if(ins>=3 && e[r].start_clips)starts.push_back(r);
            if(outs<3 || !e[r].end_clips)continue;
            for(auto it=starts.rbegin();it!=starts.rend();++it) {
                int l=*it;if((r-l)*bin>30000)break;
                int begin=(l-1)*bin,end=(r+1)*bin,p=(begin+end)/2;
                if(p<350 || n-p<350 || p-last<450)continue;
                if(reach[std::max(0,l-3)]>=end+85)continue;
                int to=std::max(e[l-1].clip_to,e[l].clip_to),from=std::min(e[r-1].clip_from,e[r].clip_from);
                bool through=to>=end+60 && from<=begin-60;
                bool pile=outs>=5 && e[l-1].start_clips+e[l].start_clips>=5 && to>=end-45 && from<=begin+45;
                if(through || pile) {cuts.push_back(p);last=p;++count;break;}
            }
        }
        if(cuts.empty()) {result.emplace_back(std::move(u));continue;}
        int start=0;cuts.push_back(n);
        for(int end:cuts) {
            Unitig piece;piece.seq=u.seq.substr(start,end-start);piece.depth=u.depth;
            result.emplace_back(std::move(piece));start=end;
        }
    }
    units=std::move(result);
    report("Split "+std::to_string(count)+" long-read paths with conflicting molecule placements");
}
} // namespace rw
