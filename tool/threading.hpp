#pragma once
#include "graph.hpp"

namespace rw {
struct SeedSite { u32 oriented=UINT32_MAX,pos=0; };
struct TargetIndex {
    Table<SeedSite> sites;
    int k,w;
    TargetIndex(const vector<Unitig>& u,int seed_k,int window,int shortest):k(seed_k),w(window) {
        vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
        for (u32 i=0;i<u.size();++i) if (u[i].seq.size()>=size_t(shortest)) {
            auto& s=u[i].seq;seq.resize(s.size());
            for (size_t j=0;j<s.size();++j) seq[j]=base_code[(u8)s[j]];
            sequence_seeds(seq,k,w,loc,seeds);
            for (const auto& a:seeds) {
                auto& e=sites.get(a.key);
                if (e.oriented==UINT32_MAX) { e.oriented=i*2+a.rev; e.pos=a.pos; }
                else e.oriented=UINT32_MAX-1;
            }
        }
    }
};
struct AnchorHit { u32 read_pos,ref_pos,oriented; };
inline u8 oriented_base(const string& s,bool rev,int i) {
    return rev?(3^base_code[(u8)s[s.size()-1-i]]):base_code[(u8)s[i]];
}
inline bool near_match(const vector<u8>& query,u32 pos,int m,const string& repl) {
    int n=repl.size(),limit=std::max(2,std::min(23,(std::max(m,n)+5)/6));
    if (std::abs(n-m)>limit) return false;
    if (!n || !m) return true;
    if (m==n) {
        int h=0;
        for (int j=0;j<n;++j) h+=query[pos+j]!=base_code[(u8)repl[j]];
        if (h<=limit) return true;
    }
    // Bounded alignment of the short gap flanked by exact anchors.
    vector<int> old(n+1,limit+1),next(n+1,limit+1);
    for (int j=0;j<=std::min(n,limit);++j) old[j]=j;
    for (int i=1;i<=m;++i) {
        int lo=std::max(1,i-limit),hi=std::min(n,i+limit);
        next[lo-1]=lo==1?i:limit+1;
        for (int j=lo;j<=hi;++j)
            next[j]=std::min({old[j]+1,next[j-1]+1,old[j-1]+(query[pos+i-1]!=base_code[(u8)repl[j-1]])});
        if (hi<n) next[hi+1]=limit+1;
        next.swap(old);
    }
    return old[n]<=limit;
}
struct Patcher {
    vector<u8> seq;vector<u32> loc;vector<Seed> seeds;vector<AnchorHit> hits;
    string gap;
    size_t patches=0;
    void run(const Bank& reads,u32 rid,const TargetIndex& index,const vector<Unitig>& unitigs,string& out) {
        reads.decode(rid,seq);int k=index.k;
        sequence_seeds(seq,k,index.w,loc,seeds);hits.clear();out.clear();out.reserve(seq.size());
        for (const auto& a:seeds) {
            const auto* site=index.sites.find(a.key);
            if (!site || site->oriented>=UINT32_MAX-1) continue;
            u32 oriented=site->oriented^a.rev;
            u32 pos=site->pos;
            if (oriented&1) pos=unitigs[oriented/2].seq.size()-k-pos;
            hits.push_back({a.pos,pos,oriented});
        }
        u32 cursor=0;
        for (size_t i=1;i<hits.size();++i) {
            const auto& cur=hits[i];
            size_t prev=i-1;
            // An isolated off-path anchor may intervene between two consistent hits.
            while (hits[prev].oriented!=cur.oriented && prev && i-prev<5 && cur.read_pos-hits[prev].read_pos<260) --prev;
            const auto& h=hits[prev]; u32 q=h.read_pos+k,t=h.ref_pos+k;
            if (cur.oriented!=h.oriented || cur.read_pos<q || q<cursor || cur.ref_pos<t) continue;
            int dq=cur.read_pos-q,dt=cur.ref_pos-t;
            if ((!dq && !dt) || std::max(dq,dt)>260 || std::abs(dq-dt)>std::max(3,std::max(dt,dq)/9)) continue;
            const auto& ref=unitigs[cur.oriented/2].seq; bool same=(dq==dt);
            gap.resize(dt);
            for (int j=0;j<dt;++j) {
                u8 b=oriented_base(ref,cur.oriented&1,t+j);
                gap[j]=letters[b]; if (same && b!=seq[q+j]) same=false;
            }
            if (same || !near_match(seq,q,dq,gap)) continue;
            for (;cursor<q;++cursor) out.push_back(letters[seq[cursor]]);
            out+=gap; cursor=cur.read_pos; ++patches;
        }
        for (;cursor<seq.size();++cursor) out.push_back(letters[seq[cursor]]);
    }
};
inline Bank correct_paths(const Bank& reads,const vector<Unitig>& u) {
    TargetIndex index(u,23,11,69);
    Bank corrected;
    u64 patches=0;
    for (size_t start=0;start<reads.size();) {
        size_t end=start;u64 len=0;
        do { len+=reads.reads[end++].len; } while(end<reads.size() && len<(20<<20));
        vector<string> result(end-start);
        #pragma omp parallel reduction(+:patches)
        {
            Patcher p;
            #pragma omp for schedule(dynamic,8)
            for (size_t i=start;i<end;++i) p.run(reads,i,index,u,result[i-start]);
            patches+=p.patches;
        }
        for (size_t i=start;i<end;++i) corrected.add(result[i-start],reads.reads[i].quality);
        start=end;
    }
    report("Patched "+std::to_string(patches)+" intervals between collinear anchors");
    return corrected;
}
} // namespace rw
