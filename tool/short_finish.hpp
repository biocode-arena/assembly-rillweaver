#pragma once
#include "links.hpp"
#include "ends.hpp"

namespace rw {
struct ContigOverlap {u32 a,b;int length;u32 fragments=0,pairs=0;};
struct OverlapPrefix {u32 first=UINT32_MAX;u16 count=0;u8 loci=0;};
struct OverlapMarker {u32 link;int coord;u32 next;bool right,rev;};

// Enumerate exact end overlaps, then ask which templates cover sequence outside
// the common interval on both unitigs. The shared interval itself gives no vote.
inline void finish_short_overlaps(vector<Unitig>& u,const Bank& raw,const vector<Mate>& mates,
                                  std::pair<int,int> insert_range) {
    constexpr int sk=17,window=7,minimum=19,max_overlap=460;
    auto hash=[](u64 word){return mix(1+word);};
    Table<OverlapPrefix> prefix;vector<u32> next(u.size()*2);
    for(u32 p=0;p<2*u.size();++p) {
        if(u[p/2].seq.size()<100)continue;
        u64 word=0;
        for(int j=0;j<sk;++j)word=(word<<2)|(end_base(u,p,j)^3);
        auto& bin=prefix.get(hash(word));next[p]=bin.first;bin.first=p;
        if(bin.count<65535)++bin.count;
    }
    if(!prefix.size())return;
    vector<vector<ContigOverlap>> found(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,64)
    for(u32 p=0;p<2*u.size();++p) {
        int limit=std::min<int>(max_overlap,int(u[p/2].seq.size())-sk);
        if(limit<minimum)continue;
        u64 word=0;
        for(int j=0;j<sk-1;++j)word|=u64(end_base(u,p,j))<<(2*j+2);
        for(int n=sk;n<=limit;++n) {
            word=(word>>2)|(u64(end_base(u,p,n-1))<<(2*(sk-1)));
            if(n<minimum)continue;
            auto* bin=prefix.find(hash(word));if(!bin || bin->count>32)continue;
            for(u32 q=bin->first;q!=UINT32_MAX;q=next[q]) {
                if(p>=q || p/2==q/2 || u[q/2].seq.size()<size_t(n+sk))continue;
                int j=sk;
                while(j<n && end_base(u,p,n-1-j)==(end_base(u,q,j)^3))++j;
                if(j==n)found[omp_get_thread_num()].push_back({p,q,n});
            }
        }
    }
    vector<ContigOverlap> v;
    for(const auto& part:found)v.insert(v.end(),part.begin(),part.end());
    if(v.empty())return;
    std::sort(v.begin(),v.end(),[](auto a,auto b) {
        if(a.a!=b.a)return a.a<b.a;
        return a.b!=b.b?a.b<b.b:a.length>b.length;
    });
    size_t dst=0;
    for(size_t i=0;i<v.size();) {
        size_t j=i+1;
        while(j<v.size() && v[j].a==v[i].a && v[j].b==v[i].b)++j;
        if(j==i+1)v[dst++]=v[i];
        i=j;
    }
    v.resize(dst);
    vector<int> degree(2*u.size());
    for(auto c:v){++degree[c.a];++degree[c.b];}
    Table<OverlapPrefix> markers;vector<OverlapMarker> marks;
    vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
    for(u32 id=0;id<v.size();++id) {
        auto c=v[id];if(degree[c.a]>12 || degree[c.b]>12)continue;
        for(int side=0;side<2;++side) {
            u32 p=side?c.b:c.a;
            int n=std::min<int>(90,u[p/2].seq.size()-c.length);
            seq.resize(n);
            for(int j=0;j<n;++j)seq[j]=side?(end_base(u,p,c.length+j)^3):end_base(u,p,c.length+n-1-j);
            sequence_seeds(seq,sk,window,loc,seeds);
            for(auto s:seeds) {
                auto& bin=markers.get(s.key);
                if(bin.count<24) {
                    marks.push_back({id,int(s.pos)+(side?c.length:-n),bin.first,bool(side),s.rev});
                    bin.first=marks.size()-1;
                }
                if(bin.count<25)++bin.count;
            }
        }
    }
    if(!markers.size())return;
    for(const auto& unit:u) {
        seq.resize(unit.seq.size());
        for(size_t j=0;j<seq.size();++j)seq[j]=base_code[(u8)unit.seq[j]];
        sequence_seeds(seq,sk,window,loc,seeds);
        for(auto s:seeds) {
            auto* m=markers.find_mut(s.key);
            if(m && m->loci<2)++m->loci;
        }
    }
    vector<u32> mate_of(raw.size(),UINT32_MAX);
    for(auto m:mates){mate_of[m.first]=m.second;mate_of[m.second]=m.first;}
    #pragma omp parallel
    {
        struct Hit {u32 link;int end;u8 side,rev,mate;};
        vector<Hit> hits;vector<u8> bases;vector<u32> positions;vector<Seed> labels;
        #pragma omp for schedule(dynamic,64)
        for(u32 rid=0;rid<raw.size();++rid) {
            u32 other=mate_of[rid];if(other<rid)continue;
            hits.clear();
            for(int mate=0;mate<((other==UINT32_MAX)?1:2);++mate) {
                raw.decode(mate?other:rid,bases);sequence_seeds(bases,sk,window,positions,labels);
                for(const auto& s:labels) {
                    const auto* bin=markers.find(s.key);if(!bin || bin->count>24 || bin->loci!=1)continue;
                    for(u32 j=bin->first;j!=UINT32_MAX;j=marks[j].next) {
                        const auto& m=marks[j];bool rev=s.rev!=m.rev;
                        int end=rev?m.coord+int(s.pos)+sk:m.coord-int(s.pos);
                        hits.push_back({m.link,end,u8(m.right),u8(rev),u8(mate)});
                    }
                }
                if(hits.size()>1500)break;
            }
            if(hits.size()<2 || hits.size()>1500)continue;
            std::sort(hits.begin(),hits.end(),[](auto a,auto b) {
                if(a.link!=b.link)return a.link<b.link;
                if(a.side!=b.side)return a.side<b.side;
                if(a.mate!=b.mate)return a.mate<b.mate;
                return a.rev!=b.rev?a.rev<b.rev:a.end<b.end;
            });
            hits.erase(std::unique(hits.begin(),hits.end(),[](auto a,auto b) {
                return a.link==b.link && a.side==b.side && a.mate==b.mate && a.rev==b.rev && a.end==b.end;
            }),hits.end());
            for(size_t i=0;i<hits.size();) {
                size_t mid=i;while(mid<hits.size() && hits[mid].link==hits[i].link && !hits[mid].side)++mid;
                size_t j=mid;while(j<hits.size() && hits[j].link==hits[i].link)++j;
                bool fragment=false,pair=false;
                for(size_t l=i;l<mid && !fragment;++l)for(size_t r=mid;r<j;++r) {
                    auto left=hits[l],right=hits[r];int span=right.end-left.end;
                    if(left.mate==right.mate && left.rev==right.rev && std::abs(span)<=2)fragment=true;
                    if(left.mate!=right.mate && !left.rev && right.rev && span>=insert_range.first && span<=insert_range.second)pair=true;
                }
                auto& c=v[hits[i].link];
                if(fragment)__atomic_fetch_add(&c.fragments,1,__ATOMIC_RELAXED);
                else if(pair)__atomic_fetch_add(&c.pairs,1,__ATOMIC_RELAXED);
                i=j;
            }
        }
    }
    vector<EndPartner> partners(2*u.size());
    auto consider=[&](u32 a,u32 b,const ContigOverlap& c) {
        int support=2*c.fragments+c.pairs;auto& old=partners[a];
        bool enough=c.fragments+c.pairs>=4 && (c.fragments || c.pairs>=5);
        if(enough && support>old.votes) {
            int second=std::max(old.votes,old.other);old={b,support,second,-c.length,{}};
        } else old.other=std::max(old.other,support);
    };
    for(const auto& c:v) {consider(c.a,c.b,c);consider(c.b,c.a,c);}
    vector<u8> ok(partners.size());
    for(u32 p=0;p<partners.size();++p) {
        auto a=partners[p];if(a.to==UINT32_MAX)continue;
        auto b=partners[a.to];
        ok[p]=b.to==p && a.votes>3*std::max(a.other,b.other);
    }
    auto result=merge_contig_ends(u,partners,ok);
    report("Confirmed "+std::to_string(result.first)+" of "+std::to_string(v.size())+" short-contig overlaps with flanking templates");
}
} // namespace rw
