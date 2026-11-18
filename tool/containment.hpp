#pragma once
#include "graph.hpp"

namespace rw {
// Match an anchored query prefix, permitting the reference to extend beyond its end.
// Each diagonal stores the furthest query coordinate reachable at a given edit cost.
template<class Equal> int anchored_edits(int n,int available,int limit,Equal equal) {
    if(n>available+limit)return limit+1;
    int start=0;
    while(start<n && start<available && equal(start,start))++start;
    if(start==n)return 0;
    constexpr int none=-1000000000;
    vector<int> previous(2*limit+3,none),next(previous.size(),none);
    int center=limit+1;previous[center]=start;
    for(int cost=1;cost<=limit;++cost) {
        for(int d=-cost;d<=cost;++d) {
            int cell=center+d,x=none;
            int same=previous[cell],less=previous[cell-1],more=previous[cell+1];
            if(same>=0 && same<n && same+d<available)x=same+1;
            if(less>=0 && less+d-1<available)x=std::max(x,less);
            if(more>=0 && more<n)x=std::max(x,more+1);
            int y=x+d;
            if(x>=0 && y>=0 && y<=available) {
                while(x<n && y<available && equal(x,y)){++x;++y;}
                if(x==n)return cost;
                next[cell]=x;
            } else next[cell]=none;
        }
        next.swap(previous);
    }
    return limit+1;
}
inline void drop_contained(vector<Unitig>& u,bool compressed) {
    constexpr int k=21,w=11;
    struct Site { u32 strand=UINT32_MAX,pos=0; };
    struct Candidate {u32 strand;int q,t;};
    Table<Site> index;vector<u32> order(u.size());std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](u32 a,u32 b) {
        if(u[a].seq.size()!=u[b].seq.size())return u[a].seq.size()>u[b].seq.size();
        return u[a].depth!=u[b].depth?u[a].depth>u[b].depth:a<b;
    });
    vector<u8> seq,remove(u.size());vector<u32> loc;vector<Seed> seeds;size_t removed=0;
    vector<Candidate> hits;
    for(u32 id:order) {
        const auto& s=u[id].seq;int n=s.size();if(n<160)continue;
        seq.resize(n);for(int i=0;i<n;++i)seq[i]=base_code[(u8)s[i]];
        sequence_seeds(seq,k,w,loc,seeds);hits.clear();
        int sample=std::max<int>(1,seeds.size()/32);
        for(size_t j=0;j<seeds.size();j+=sample) {
            auto a=seeds[j];auto* site=index.find(a.key);if(!site)continue;
            bool rev=(site->strand^a.rev)&1;u32 strand=(site->strand&~1u)|rev;
            int q=rev?n-k-a.pos:a.pos,t=site->pos;
            if(t-q >=-std::max(3,n/65) && t+n-q<=int(u[strand/2].seq.size())+std::max(3,n/65))
                hits.push_back({strand,q,t});
        }
        std::sort(hits.begin(),hits.end(),[](auto a,auto b) {
            if(a.strand!=b.strand)return a.strand<b.strand;
            return a.t-a.q<b.t-b.q;
        });
        string reverse;
        for(size_t i=0;i<hits.size();) {
            size_t j=i+1;auto h=hits[i];
            const auto& bigger=u[h.strand/2];
            bool low=u[id].depth<=3 || u[id].depth*2.5f<bigger.depth;
            int limit=n>150000?0:std::min(170,n/(low?(compressed?68:140):400));
            while(j<hits.size() && hits[j].strand==h.strand &&
                  (hits[j].t-hits[j].q)-(hits[i].t-hits[i].q)<=limit+2)++j;
            if(j-i>=2) {
                for(size_t z=i+1;z<j;++z)if(std::abs(hits[z].q-n/2)<std::abs(h.q-n/2))h=hits[z];
                if((h.strand&1)&&reverse.empty())reverse=reverse_complement(s);
                const string& q=(h.strand&1)?reverse:s;const string& t=bigger.seq;
                int left=anchored_edits(h.q,h.t,limit,[&](int x,int y){return q[h.q-1-x]==t[h.t-1-y];});
                if(left<=limit) {
                    int right=anchored_edits(n-h.q-k,t.size()-h.t-k,limit-left,
                        [&](int x,int y){return q[h.q+k+x]==t[h.t+k+y];});
                    if(left+right<=limit) {remove[id]=1;++removed;break;}
                }
            }
            i=j;
        }
        if(!remove[id])for(const auto& a:seeds) {
            auto& v=index.get(a.key);if(v.strand==UINT32_MAX)v={id*2+a.rev,a.pos};
        }
    }
    size_t dst=0;
    for(size_t i=0;i<u.size();++i)if(!remove[i]){if(dst!=i)u[dst]=std::move(u[i]);++dst;}
    u.resize(dst);report("Removed "+std::to_string(removed)+" contained paths");
}
} // namespace rw
