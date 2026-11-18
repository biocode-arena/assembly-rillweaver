#pragma once
#include "threading.hpp"
#include "ends.hpp"

namespace rw {
struct EndMarker {u32 port=UINT32_MAX,distance=0;bool rev=false;};
struct EndCluster {u32 port;int q,center,left,right;bool out;};
struct LongBridge {u32 a,b,rid;int gap,pos;bool rev;};

inline void bridge_long_paths(vector<Unitig>& u,const Bank& reads,const Bank& raw,const vector<u32>& raw_ids) {
    constexpr int k=23,w=13,anchor_min=1250,window=940;
    Table<EndMarker> markers;
    vector<u8> sequence;vector<u32> positions;vector<Seed> labels;
    // Keep markers specific to one endpoint. Flanks shared by different candidate ends
    // cannot by themselves assign a molecule to one of those ends.
    for(u32 port=0;port<2*u.size();++port) {
        auto& s=u[port/2].seq;int n=s.size();if(n<anchor_min)continue;
        int take=std::min(window,n/2);sequence.resize(take);
        for(int j=0;j<take;++j)sequence[j]=(port&1)?base_code[(u8)s[n-take+j]]:(base_code[(u8)s[take-1-j]]^3);
        sequence_seeds(sequence,k,w,positions,labels);
        for(const auto& a:labels) {
            auto& m=markers.get(a.key);
            if(m.port==UINT32_MAX)m={port,u32(take)-a.pos,a.rev};
            else m.port=UINT32_MAX-1;
        }
    }
    if(!markers.size())return;
    vector<vector<EndCluster>> visits(raw_ids.size());
    #pragma omp parallel
    {
        struct Match {u32 port;int end,marker;bool out;};
        vector<u8> seq;vector<u32> loc;vector<Seed> seeds;vector<Match> hit;
        #pragma omp for schedule(dynamic,16)
        for(u32 rid=0;rid<raw_ids.size();++rid) {
            reads.decode(rid,seq);sequence_seeds(seq,k,w,loc,seeds);hit.clear();int n=seq.size();
            for(const auto& a:seeds) {
                auto* m=markers.find(a.key);if(!m || m->port>=UINT32_MAX-1)continue;
                bool out=a.rev==m->rev;
                int q=int(a.pos)+(out?int(m->distance):k-int(m->distance));
                if(q>30 && q<n-30)hit.push_back({m->port,q,int(a.pos)+k/2,out});
            }
            if(hit.size()<8)continue;
            std::sort(hit.begin(),hit.end(),[](auto a,auto b) {
                if(a.port!=b.port)return a.port<b.port;
                if(a.out!=b.out)return a.out<b.out;
                return a.end<b.end;
            });
            auto& list=visits[rid];
            for(size_t i=0;i<hit.size();) {
                size_t j=i+1;auto first=hit[i];int lo=first.marker,hi=lo;
                while(j<hit.size() && hit[j].port==first.port && hit[j].out==first.out && hit[j].end-first.end<=30) {
                    lo=std::min(lo,hit[j].marker);hi=std::max(hi,hit[j].marker);++j;
                }
                if(j-i>=4 && hi-lo>=55) {
                    int estimate=hit[(i+j)/2].end,best=-1,alternative=0;
                    const auto& target=u[first.port/2].seq;
                    auto base=[&](int offset) {
                        return (first.port&1)?base_code[(u8)target[target.size()-1-offset]]:(base_code[(u8)target[offset]]^3);
                    };
                    // Anchor the actual sequence cut with an exact terminal match.
                    for(int d=0;d<=22 && best<0;++d)for(int sign:{1,-1}) {
                        if(!d && sign<0)continue;
                        int q=estimate+sign*d;
                        if(q<31 || n-q<31)continue;
                        int run=0;
                        if(first.out){while(run<31 && seq[q-1-run]==base(run))++run;}
                        else {while(run<31 && seq[q+run]==(base(run)^3))++run;}
                        if(run>=23){if(best<0)best=q;else ++alternative;}
                    }
                    if(best>=0 && !alternative)list.push_back({first.port,best,(lo+hi)/2,lo,hi,first.out});
                }
                i=j;
            }
            std::sort(list.begin(),list.end(),[](auto a,auto b){return a.center<b.center;});
        }
    }
    vector<u8> repeat(u.size());
    auto get_bridges=[&] {
        vector<LongBridge> links;
        for(u32 rid=0;rid<visits.size();++rid) {
            const auto& list=visits[rid];int previous=-1;
            for(int j=0;j<int(list.size());++j) {
                auto b=list[j];if(repeat[b.port/2])continue;
                if(b.out) {previous=j;continue;}
                if(previous<0)continue;
                auto a=list[previous];previous=-1;
                if(a.port==b.port || b.center-a.center<90)continue;
                int gap=b.q-a.q,shared=std::max(0,-gap);
                if(shared>1800 || a.left+55>std::min(a.q,b.q) || b.right-55<std::max(a.q,b.q))continue;
                bool rev=a.port>b.port;
                links.push_back({std::min(a.port,b.port),std::max(a.port,b.port),rid,gap,a.q,rev});
            }
        }
        std::sort(links.begin(),links.end(),[](auto a,auto b){
            if(a.a!=b.a)return a.a<b.a;
            if(a.b!=b.b)return a.b<b.b;
            return a.rid!=b.rid?a.rid<b.rid:a.gap<b.gap;
        });
        links.erase(std::unique(links.begin(),links.end(),[](auto a,auto b){return a.a==b.a && a.b==b.b && a.rid==b.rid;}),links.end());
        return links;
    };
    auto candidates=get_bridges();vector<int> degree(u.size()*2);
    for(size_t i=0;i<candidates.size();) {
        size_t j=i+1;auto v=candidates[i];
        while(j<candidates.size()&&candidates[j].a==v.a&&candidates[j].b==v.b)++j;
        if(j-i>=3){++degree[v.a];++degree[v.b];}
        i=j;
    }
    bool skipped=false;
    for(size_t i=0;i<u.size();++i)if(degree[i*2]>1 && degree[i*2+1]>1) {repeat[i]=1;skipped=true;}
    if(skipped)candidates=get_bridges();
    vector<EndPartner> partners(u.size()*2);
    auto consider=[&](u32 a,u32 b,int n,int gap,string s) {
        auto& v=partners[a];
        if(n>v.votes) {int alt=std::max(v.votes,v.other);v={b,n,alt,gap,std::move(s)};}
        else v.other=std::max(v.other,n);
    };
    vector<int> lengths;vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
    for(size_t i=0;i<candidates.size();) {
        size_t j=i+1;auto v=candidates[i];
        while(j<candidates.size() && candidates[j].a==v.a && candidates[j].b==v.b)++j;
        int votes=j-i;
        if(votes>=2) {
            lengths.clear();for(size_t z=i;z<j;++z)lengths.push_back(candidates[z].gap);
            std::sort(lengths.begin(),lengths.end());int median=lengths[votes/2],tol=std::max(2,std::abs(median)/45);
            vector<LongBridge> near;
            for(size_t z=i;z<j;++z)if(std::abs(candidates[z].gap-median)<=tol)near.push_back(candidates[z]);
            bool valid=near.size()*5>=size_t(votes)*4;
            string insert;int gap=median;
            if(valid && gap<0) {
                auto& a=u[v.a/2].seq;auto& b=u[v.b/2].seq;int found=0;
                for(int dist=0;dist<=std::min(tol+1,20) && !found;++dist)for(int dir:{1,-1}) {
                    int n=-median+dist*dir;
                    if(n<1 || n>=int(std::min(a.size(),b.size())))continue;
                    bool same=true;
                    for(int z=0;z<n && same;++z) {
                        u8 left=(v.a&1)?base_code[(u8)a[a.size()-n+z]]:(base_code[(u8)a[n-1-z]]^3);
                        u8 right=(v.b&1)?(base_code[(u8)b[b.size()-1-z]]^3):base_code[(u8)b[z]];
                        same=left==right;
                    }
                    if(same){found=n;break;}
                }
                valid=found>0;gap=-found;
            } else if(valid && gap>=0) {
                std::sort(near.begin(),near.end(),[&](auto a,auto b){
                    float x=raw.reads[raw_ids[a.rid]].quality,y=raw.reads[raw_ids[b.rid]].quality;
                    return x!=y?x>y:a.rid<b.rid;
                });
                if(near.size()>23)near.resize(23);
                vector<string> strings;
                for(auto c:near)if(c.gap>=0)strings.push_back(reads.slice(c.rid,c.pos,c.gap,c.rev));
                if(strings.size()<2)valid=false;
                else if(gap<50) {
                    int best=0;
                    for(const auto& s:strings) {
                        int n=std::count(strings.begin(),strings.end(),s);
                        if(n>best){best=n;insert=s;}
                    }
                    valid=best>=2 && best*3>=int(strings.size())*2;gap=insert.size();
                } else {
                    std::unordered_map<u64,int> observations;vector<vector<u64>> signatures(strings.size());
                    for(size_t z=0;z<strings.size();++z) {
                        seq.resize(strings[z].size());for(size_t t=0;t<seq.size();++t)seq[t]=base_code[(u8)strings[z][t]];
                        sequence_seeds(seq,19,11,loc,seeds);
                        auto& sig=signatures[z];
                        for(auto a:seeds)sig.push_back(a.key);
                        std::sort(sig.begin(),sig.end());sig.erase(std::unique(sig.begin(),sig.end()),sig.end());
                        for(u64 key:sig)++observations[key];
                    }
                    double best=-1;int consistent=0;
                    for(size_t z=0;z<strings.size();++z) {
                        auto& sig=signatures[z];int common=0;
                        for(u64 key:sig)common+=observations[key]*2>int(strings.size());
                        double fraction=double(common)/std::max<size_t>(1,sig.size());
                        if(fraction>=.72)++consistent;
                        if(fraction>best){best=fraction;insert=strings[z];}
                    }
                    valid=best>=.90 && consistent*4>=int(strings.size())*3;gap=insert.size();
                }
            }
            if(valid) {
                consider(v.a,v.b,votes,gap,insert);
                consider(v.b,v.a,votes,gap,reverse_complement(insert));
            } else {
                partners[v.a].other=std::max(partners[v.a].other,votes);
                partners[v.b].other=std::max(partners[v.b].other,votes);
            }
        }
        i=j;
    }
    vector<u8> ok(partners.size());
    for(u32 p=0;p<partners.size();++p) {
        auto& a=partners[p];if(a.to==UINT32_MAX)continue;
        auto& b=partners[a.to];int required=(a.gap>6000 || p/2==a.to/2)?5:3;
        ok[p]=b.to==p && a.votes>=required && a.votes>4*std::max(a.other,b.other);
    }
    auto [joins,filled]=merge_contig_ends(u,partners,ok);
    report("Bridged "+std::to_string(joins)+" long-contig ends with "+std::to_string(filled)+" compressed gap bases");
}
} // namespace rw
