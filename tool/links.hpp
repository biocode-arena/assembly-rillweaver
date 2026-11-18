#pragma once
#include "graph.hpp"

namespace rw {
struct TipSeed {u32 port,pos;u8 rev;};
struct TipGroup {TipSeed first{};u32 more=UINT32_MAX;u8 n=0;};
struct TipExtra {TipSeed v;u32 next;};
struct TipMatch {u32 port;int q,aligned;bool out;};
struct Bridge {
    u32 a,b,rid;int gap,pos;bool rev;
};
struct ChoiceLink {u32 to=UINT32_MAX;int gap=0;string insert;int support=0;};
inline u8 end_base(const vector<Unitig>& u,u32 port,int inward_offset) {
    const auto& s=u[port/2].seq;
    return (port&1)?base_code[(u8)s[s.size()-1-inward_offset]]:(base_code[(u8)s[inward_offset]]^3);
}
inline void join_dead_ends(vector<Unitig>& units,const Bank& bank,u32 count) {
    constexpr int k=21,w=9,tail=100;
    Topology topo(units,renumber(units));Table<TipGroup> index;vector<TipExtra> extra;
    vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
    for(u32 port=0;port<units.size()*2;++port) {
        const auto& u=units[port/2];u32 out=(port&1)?u.b:(u.a^1);
        if(u.seq.size()<75 || topo.degree(out) || topo.degree(out^1)!=1)continue;
        int len=std::min<int>(tail,u.seq.size());seq.resize(len);
        for(int i=0;i<len;++i) seq[len-1-i]=end_base(units,port,i);
        sequence_seeds(seq,k,w,loc,seeds);
        for(const auto& a:seeds) {
            TipSeed site{port,u32(len)-a.pos,(u8)a.rev};auto& head=index.get(a.key);
            if(!head.n)head.first=site;
            else if(head.n<4){extra.push_back({site,head.more});head.more=extra.size()-1;}
            if(head.n<5)++head.n;
        }
    }
    if(!index.size())return;
    vector<vector<Bridge>> buffers(omp_get_max_threads());
    #pragma omp parallel
    {
        vector<u8> s;vector<u32> positions;vector<Seed> list;vector<TipMatch> ends;
        auto& buf=buffers[omp_get_thread_num()];
        #pragma omp for schedule(dynamic,64)
        for(u32 rid=0;rid<count;++rid) {
            bank.decode(rid,s);int n=s.size();sequence_seeds(s,k,w,positions,list);ends.clear();
            for(const auto& anchor:list) {
                auto* g=index.find(anchor.key);if(!g || g->n>4)continue;
                auto check=[&](TipSeed v) {
                    bool out=anchor.rev==v.rev;
                    int q=out?int(anchor.pos+v.pos):int(anchor.pos)-int(v.pos)+k;
                    if(q<16||q>n-16)return;
                    for(auto e:ends)if(e.port==v.port && e.q==q && e.out==out)return;
                    int max=std::min<int>(units[v.port/2].seq.size(),out?q:n-q);
                    int j=0;
                    if(out)while(j<max && s[q-1-j]==end_base(units,v.port,j))++j;
                    else while(j<max && s[q+j]==(end_base(units,v.port,j)^3))++j;
                    if(j>=28)ends.push_back({v.port,q,j,out});
                };
                check(g->first);
                for(u32 ref=g->more;ref!=UINT32_MAX;ref=extra[ref].next)check(extra[ref].v);
            }
            for(auto a:ends)if(a.out)for(auto b:ends)if(!b.out && a.port/2!=b.port/2) {
                int gap=b.q-a.q,overlap=std::max(0,-gap);
                if(a.aligned<overlap+20 || b.aligned<overlap+20 || gap>105)continue;
                bool rev=a.port>b.port;
                buf.push_back({std::min(a.port,b.port),std::max(a.port,b.port),rid,gap,a.q,rev});
            }
        }
    }
    vector<Bridge> bridges;for(auto& bag:buffers)bridges.insert(bridges.end(),bag.begin(),bag.end());
    std::sort(bridges.begin(),bridges.end(),[](auto a,auto b) {
        if(a.a!=b.a)return a.a<b.a;
        if(a.b!=b.b)return a.b<b.b;
        if(a.gap!=b.gap)return a.gap<b.gap;
        return a.rid!=b.rid?a.rid<b.rid:a.pos<b.pos;
    });
    vector<ChoiceLink> links(units.size()*2);vector<int> second(links.size());
    for(size_t i=0;i<bridges.size();) {
        size_t j=i+1;auto v=bridges[i];
        while(j<bridges.size() && bridges[j].a==v.a && bridges[j].b==v.b && bridges[j].gap==v.gap)++j;
        int support=1;
        for(size_t z=i+1;z<j;++z)if(bridges[z-1].rid!=bridges[z].rid)++support;
        if(support>=2 || v.gap<=-42) {
            string insert;if(v.gap>0) {
                insert=bank.slice(v.rid,v.pos,v.gap,v.rev);
                int agree=0;u32 prev=UINT32_MAX;
                for(size_t z=i;z<j;++z) {
                    auto x=bridges[z];
                    if(x.rid!=prev && bank.slice(x.rid,x.pos,x.gap,x.rev)==insert) {++agree;prev=x.rid;}
                }
                if(agree*5<support*4 || agree<2){i=j;continue;}
                support=agree;
            }
            auto consider=[&](u32 a,u32 b,string s) {
                if(support>links[a].support) {
                    second[a]=links[a].support;links[a]={b,v.gap,std::move(s),support};
                } else second[a]=std::max(second[a],support);
            };
            consider(v.a,v.b,insert);consider(v.b,v.a,reverse_complement(insert));
        }
        i=j;
    }
    vector<u8> ok(links.size());
    for(size_t p=0;p<links.size();++p)if(links[p].to!=UINT32_MAX) {
        u32 q=links[p].to;
        ok[p]=links[q].to==p && links[q].gap==links[p].gap &&
              links[p].support>3*second[p] && links[q].support>3*second[q];
    }
    vector<Unitig> result;vector<u8> used(units.size());int joined=0;
    auto walk=[&](u32 p) {
        if(used[p/2])return;
        if(!ok[p^1] && !ok[p]) {used[p/2]=1;result.emplace_back(std::move(units[p/2]));return;}
        Unitig path;path.a=(p&1)?units[p/2].b^1:units[p/2].a;
        double weight=0;size_t bases=0;int skip=0;
        while(!used[p/2]) {
            used[p/2]=1;const auto& e=units[p/2];
            const string& seq=e.seq;size_t n=seq.size()-skip;
            if(p&1) {
                size_t start=path.seq.size();path.seq.resize(start+n);
                for(size_t j=0;j<n;++j)path.seq[start+n-1-j]=letters[base_code[(u8)seq[j]]^3];
            } else path.seq.append(seq,skip,n);
            weight+=e.depth*n;bases+=n;
            path.b=(p&1)?e.a^1:e.b;
            u32 end=p^1;if(!ok[end])break;
            const auto& link=links[end];if(used[link.to/2])break;
            path.seq+=link.insert;skip=std::max(0,-link.gap);p=link.to;++joined;
        }
        path.depth=weight/std::max<size_t>(1,bases);result.emplace_back(std::move(path));
    };
    for(u32 p=0;p<links.size();++p)if(!ok[p])walk(p);
    for(u32 p=0;p<links.size();p+=2)walk(p);
    units=std::move(result);
    report("Connected "+std::to_string(joined)+" pairs of graph tips with spanning fragments");
}
} // namespace rw
