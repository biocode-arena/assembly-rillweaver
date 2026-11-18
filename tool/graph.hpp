#pragma once
#include "common.hpp"

namespace rw {
constexpr u64 prime=0x100000001b3ULL;
inline const auto powers=[]{
    std::array<u64,2048> a{}; a[0]=1;
    for (size_t i=1;i<a.size();++i) a[i]=a[i-1]*prime;
    return a;
}();
struct Prefix {
    vector<u64> f,r;
    void fill(const vector<u8>& seq) {
        size_t n=seq.size(); f.resize(n+1); r.resize(n+1); f[0]=r[0]=0;
        for (size_t i=0;i<n;++i) {
            f[i+1]=f[i]*prime+(seq[i]+1);
            r[i+1]=r[i]*prime+((seq[n-1-i]^3)+1);
        }
    }
    u64 key(u32 p,u32 len) const {
        size_t q=f.size()-1-p-len;
        u64 a=f[p+len]-f[p]*powers[len],b=r[q+len]-r[q]*powers[len];
        u64 h=mix(std::min(a,b) ^ (u64(len)*0x9e3779b97f4a7c15ULL));
        return h?h:1;
    }
};
inline const auto seed_ranks=[]{
    std::array<u32,1<<18> a{};
    for (u32 i=0;i<a.size();++i) {
        u32 r=0,v=i;
        for (int j=0;j<9;++j) { r=(r<<2)|((v^3)&3); v>>=2; }
        a[i]=mix(std::min(i,r));
    }
    return a;
}();
// A closed syncmer selects a center using the two end positions of a small window.
// Using the same center rule for multiple k values permits longer vertex labels.
inline void anchors(const vector<u8>& seq,int k,int w,vector<u32>& out) {
    out.clear();
    int n=seq.size();
    if (n<k) return;
    int offset=(k-9-w+1)/2, count=n-k+1, end=offset+count+w-1;
    u32 bits=0,hashes[64]; int queue[64],left=0,right=0;
    for (int i=offset;i<offset+8;++i) bits=(bits<<2)|seq[i];
    for (int pos=offset;pos<end;++pos) {
        bits=((bits<<2)|seq[pos+8])&((1<<18)-1);
        u32 val=seed_ranks[bits]; int t=pos-offset, first=t-w+1;
        hashes[t&63]=val;
        if (left<right && queue[left&63]<first) ++left;
        while (left<right && hashes[queue[(right-1)&63]&63]>=val) --right;
        queue[(right++)&63]=t;
        if (first>=0) {
            u32 minval=hashes[queue[left&63]&63];
            if (hashes[first&63]==minval || val==minval) out.push_back(first);
        }
    }
}
struct Seed { u64 key; u32 pos; bool rev; };
inline void sequence_seeds(const vector<u8>& seq,int k,int w,vector<u32>& loc,vector<Seed>& result) {
    anchors(seq,k,w,loc); result.clear(); result.reserve(loc.size());
    if (loc.empty()) return;
    u64 f=0,r=0,mask=(u64(1)<<(k*2))-1;
    size_t next=0;
    for (size_t j=0;j<seq.size();++j) {
        f=((f<<2)|seq[j])&mask;
        r=(r>>2)|(u64(seq[j]^3)<<(2*k-2));
        if (j+1==loc[next]+k) {
            u64 h=mix(std::min(f,r));
            result.push_back({h?h:1,loc[next],r<f});
            if (++next==loc.size()) break;
        }
    }
}
inline std::pair<u64,bool> vertex_at(const u8* data,u32 pos,int k) {
    u64 f=0,r=0;
    for (int i=0;i<k;++i) {
        f=f*prime+(Bank::get(data,pos+i)+1);
        r=r*prime+((Bank::get(data,pos+k-1-i)^3)+1);
    }
    return {mix(std::min(f,r)),r<f};
}
constexpr int partitions=256;
struct Support { u32 rid=0,pos=0; u16 gap=0,count=0; };
struct Observation { u64 key; u32 rid,pos; u16 gap,weight; };
struct Piece { u32 a=0,b=0; Support rep; };
struct Unitig {
    u32 a=0,b=0; float depth=0,head=0,tail=0; bool circular=false;u8 blocked_ends=0;
    string seq;
};
struct Params {
    int k=31,w=9,minimum=1,carry_weight=3;
    int tip=210,bubble=310;
    bool long_reads=false,adaptive=false;
};
inline vector<Piece> count_pieces(const Bank& reads,const Params& par,u32 raw_count) {
    vector<Table<Support>> counts(partitions);
    int nt=omp_get_max_threads();
    vector<vector<vector<Observation>>> bags(nt,vector<vector<Observation>>(partitions));
    for (size_t b=0;b<reads.size();) {
        size_t end=b; u64 bases=0;
        do { bases+=reads.reads[end++].len; } while (end<reads.size() && bases<(32<<20));
        #pragma omp parallel
        {
            vector<u8> seq; vector<u32> loc; Prefix prefix;
            auto& local=bags[omp_get_thread_num()];
            #pragma omp for schedule(dynamic,64)
            for (size_t rid=b;rid<end;++rid) {
                reads.decode(rid,seq);
                anchors(seq,par.k,par.w,loc);
                if (loc.size()<2) continue;
                prefix.fill(seq);
                u16 kind=rid>=raw_count?512:(par.adaptive && reads.reads[rid].quality<=10?256:0);
                for (size_t j=1;j<loc.size();++j) {
                    u32 p=loc[j-1],gap=loc[j]-p;
                    u64 h=prefix.key(p,par.k+gap);
                    local[h>>56].push_back({h,(u32)rid,p,(u16)gap,kind});
                }
            }
        }
        #pragma omp parallel for schedule(dynamic,1)
        for (int s=0;s<partitions;++s) {
            auto& table=counts[s];
            for (auto& bag:bags) {
                for (const auto& o:bag[s]) {
                    auto& x=table.get(o.key);
                    if (!x.gap || o.rid<x.rid || (o.rid==x.rid && o.pos<x.pos)) {
                        x.rid=o.rid; x.pos=o.pos; x.gap=(x.gap&768)|o.gap;
                    }
                    x.gap|=o.weight;
                    if (o.weight!=512 && x.count<65535) ++x.count;
                }
                bag[s].clear();
            }
        }
        b=end;
    }
    bags.clear();
    vector<vector<Piece>> result(partitions);
    #pragma omp parallel for
    for (int s=0;s<partitions;++s) {
        counts[s].each([&](u64,const Support& v){
            if (v.count>=par.minimum || (v.gap&768)) {
                Support rep=v; rep.gap&=255;
                if (v.gap&512) rep.count=std::max<int>(rep.count,par.carry_weight);
                result[s].push_back({0,0,rep});
            }
        });
        counts[s].clear();
        std::sort(result[s].begin(),result[s].end(),[](const Piece& a,const Piece& b){
            return a.rep.rid!=b.rep.rid?a.rep.rid<b.rep.rid:a.rep.pos<b.rep.pos;
        });
    }
    size_t n=0;
    for (const auto& r:result) n+=r.size();
    vector<Piece> edges; edges.reserve(n);
    for (auto& r:result) { edges.insert(edges.end(),r.begin(),r.end()); vector<Piece>().swap(r); }
    return edges;
}
struct Endpoint { u64 key; u32 tag; };
inline u32 connect(vector<Piece>& edges,const Bank& reads,int k) {
    int nt=omp_get_max_threads();
    vector<vector<vector<Endpoint>>> buckets(nt,vector<vector<Endpoint>>(partitions));
    #pragma omp parallel
    {
        auto& dst=buckets[omp_get_thread_num()];
        #pragma omp for schedule(static)
        for (size_t i=0;i<edges.size();++i) {
            auto rep=edges[i].rep;
            const auto* data=reads.data(rep.rid);
            for (u32 j=0;j<2;++j) {
                auto v=vertex_at(data,rep.pos+j*rep.gap,k);
                dst[v.first>>56].push_back({v.first,(u32)(i*4+j*2+v.second)});
            }
        }
    }
    vector<vector<Endpoint>> parts(partitions);
    vector<u32> sizes(partitions+1,0);
    #pragma omp parallel for schedule(dynamic,1)
    for (int s=0;s<partitions;++s) {
        auto& vec=parts[s]; size_t n=0;
        for (auto& bag:buckets) n+=bag[s].size();
        vec.reserve(n);
        for (auto& bag:buckets) {
            vec.insert(vec.end(),bag[s].begin(),bag[s].end());
            vector<Endpoint>().swap(bag[s]);
        }
        std::sort(vec.begin(),vec.end(),[](const auto& a,const auto& b){return a.key<b.key;});
        for (size_t i=0;i<n;++i) if (!i || vec[i-1].key!=vec[i].key) ++sizes[s+1];
    }
    std::partial_sum(sizes.begin(),sizes.end(),sizes.begin());
    #pragma omp parallel for schedule(dynamic,1)
    for (int s=0;s<partitions;++s) {
        const auto& vec=parts[s]; u32 id=sizes[s];
        for (size_t i=0;i<vec.size();++i) {
            if (i && vec[i-1].key!=vec[i].key) ++id;
            u32 tag=vec[i].tag, port=(id<<1)|(tag&1);
            auto& e=edges[tag>>2];
            if (tag&2) e.b=port; else e.a=port;
        }
        vector<Endpoint>().swap(parts[s]);
    }
    return sizes.back();
}

template<class E> inline u32 source(const vector<E>& edges,u32 arc) {
    const E& e=edges[arc/2]; return (arc&1)?(e.b^1):e.a;
}
template<class E> inline u32 target(const vector<E>& edges,u32 arc) {
    const E& e=edges[arc/2]; return (arc&1)?(e.a^1):e.b;
}
struct Topology {
    vector<u32> offset,arcs;
    template<class E> Topology(const vector<E>& edges,u32 nodes) {
        offset.assign(nodes*2+1,0);
        for (const auto& e:edges) { ++offset[e.a+1]; ++offset[(e.b^1)+1]; }
        std::partial_sum(offset.begin(),offset.end(),offset.begin());
        arcs.resize(edges.size()*2);
        auto cursor=offset;
        for (u32 i=0;i<edges.size();++i) {
            arcs[cursor[edges[i].a]++]=2*i; arcs[cursor[edges[i].b^1]++]=2*i+1;
        }
    }
    u32 degree(u32 p) const { return offset[p+1]-offset[p]; }
    bool regular(u32 p) const { return degree(p)==1 && degree(p^1)==1; }
    u32 first(u32 p) const { return arcs[offset[p]]; }
};
template<class E,class F> void paths(const vector<E>& edges,const Topology& g,F emit) {
    vector<u8> used(edges.size());
    vector<u32> path;
    auto walk=[&](u32 arc) {
        u32 begin=source(edges,arc),end=begin;
        path.clear();
        while (!used[arc/2]) {
            used[arc/2]=1; path.push_back(arc); end=target(edges,arc);
            if (!g.regular(end)) break;
            arc=g.first(end);
        }
        emit(begin,end,begin==end && g.regular(end),path);
    };
    for (u32 i=0;i<edges.size()*2;++i)
        if (!used[i/2] && !g.regular(source(edges,i))) walk(i);
    for (u32 i=0;i<edges.size();++i) if (!used[i]) walk(2*i);
}
inline vector<Unitig> condense(const Bank& reads,const vector<Piece>& edges,u32 nodes,int k) {
    Topology g(edges,nodes);
    vector<Unitig> out;
    paths(edges,g,[&](u32 a,u32 b,bool cycle,const vector<u32>& path){
        Unitig u; u.a=a; u.b=b; u.circular=cycle;
        u64 span=0,sum=0;
        for (u32 arc:path) {
            auto rep=edges[arc/2].rep;
            span+=rep.gap; sum+=u64(rep.gap)*rep.count;
        }
        u.seq.reserve(span+k);
        for (u32 arc:path) {
            auto rep=edges[arc/2].rep;
            const u8* data=reads.data(rep.rid); bool rev=arc&1;
            u32 n=u.seq.empty()?rep.gap+k:rep.gap;
            u32 p=rep.pos+(rev?0:k+rep.gap-n);
            size_t start=u.seq.size(); u.seq.resize(start+n);
            if (rev) for (u32 j=0;j<n;++j) u.seq[start+n-1-j]=letters[Bank::get(data,p+j)^3];
            else for (u32 j=0;j<n;++j) u.seq[start+j]=letters[Bank::get(data,p+j)];
        }
        u.depth=float(sum)/span;
        u.head=edges[path.front()/2].rep.count;
        u.tail=edges[path.back()/2].rep.count;
        out.emplace_back(std::move(u));
    });
    return out;
}
inline u32 renumber(vector<Unitig>& u) {
    u32 largest=0;
    for (const auto& e:u) largest=std::max({largest,e.a/2,e.b/2});
    vector<u32> ids(largest+1,UINT32_MAX); u32 n=0;
    for (auto& e:u) {
        for (auto* port:{&e.a,&e.b}) {
            u32& i=ids[*port/2];
            if (i==UINT32_MAX) i=n++;
            *port=i*2+(*port&1);
        }
    }
    return n;
}
inline vector<Unitig> recompact(vector<Unitig>& old,int k) {
    u32 n=renumber(old); Topology g(old,n);
    vector<Unitig> out;
    paths(old,g,[&](u32 a,u32 b,bool cycle,const vector<u32>& path){
        if (path.size()==1 && !(path.front()&1)) {
            auto& e=old[path.front()/2]; e.circular|=cycle; out.emplace_back(std::move(e));
            return;
        }
        Unitig u; u.a=a; u.b=b; u.circular=cycle;
        size_t span=0; double sum=0;
        for (u32 arc:path) {
            const auto& e=old[arc/2]; size_t n=e.seq.size()-k;
            span+=n; sum+=n*e.depth;
        }
        u.seq.reserve(span+k);
        for (u32 arc:path) {
            const auto& e=old[arc/2]; bool rev=arc&1;
            size_t skip=u.seq.empty()?0:k, len=e.seq.size()-skip;
            if (!rev) u.seq.append(e.seq,skip,len);
            else {
                size_t start=u.seq.size(); u.seq.resize(start+len);
                for (size_t i=0;i<len;++i) u.seq[start+len-1-i]=letters[base_code[(u8)e.seq[i]]^3];
            }
        }
        auto f=path.front(),l=path.back();
        u.head=(f&1)?old[f/2].tail:old[f/2].head;
        u.tail=(l&1)?old[l/2].head:old[l/2].tail;
        u.depth=float(sum/span); out.emplace_back(std::move(u));
    });
    return out;
}
inline void trim_shared(vector<Unitig>& u,int k,int min_span) {
    if (u.empty()) return;
    Topology g(u,renumber(u));
    vector<std::array<int,2>> trim(u.size());
    for(u32 i=0;i<u.size();++i) {
        if(u[i].circular)continue;
        for(int side=0;side<2;++side) {
            u32 port=side?u[i].b:(u[i].a^1);
            for(u32 j=g.offset[port];j<g.offset[port+1];++j) {
                u32 neighbor=g.arcs[j]/2;
                if(neighbor!=i && u[neighbor].seq.size()>=size_t(min_span+k/2)) {
                    trim[i][side]=k/2;break;
                }
            }
        }
        int remain=int(u[i].seq.size())-trim[i][0]-trim[i][1];
        if(remain<min_span && remain*2>=min_span && u[i].seq.size()>=size_t(min_span)) {
            int budget=u[i].seq.size()-min_span;
            if(trim[i][0] && trim[i][1]) {
                trim[i][0]=std::min(trim[i][0],budget/2);
                trim[i][1]=std::min(trim[i][1],budget-trim[i][0]);
            } else for(int& v:trim[i])v=std::min(v,budget);
        }
    }
    for(size_t i=0;i<u.size();++i) {
        if(u[i].circular) {u[i].seq.resize(u[i].seq.size()-k);u[i].circular=false;}
        else if(trim[i][0] || trim[i][1])
            u[i].seq=u[i].seq.substr(trim[i][0],u[i].seq.size()-trim[i][0]-trim[i][1]);
    }
}
inline void clean(vector<Unitig>& u,const Params& par) {
    int k=par.k;
    for (int round=0;round<12 && !u.empty();++round) {
        Topology g(u,renumber(u));
        vector<u8> remove(u.size()); size_t nremove=0;
        for (size_t i=0;i<u.size();++i) {
            const auto& e=u[i];
            if (e.seq.size()>size_t(k+std::max(par.tip,par.bubble))) continue;
            for (u32 arc:{u32(i*2),u32(i*2+1)}) {
                u32 p=source(u,arc),q=target(u,arc);
                if (g.degree(p)<2) continue;
                float alternative=0; bool bubble=false;
                for (u32 j=g.offset[p];j<g.offset[p+1];++j) {
                    u32 other=g.arcs[j]; if (other/2==i) continue;
                    const auto& o=u[other/2];
                    if (target(u,other)==q && o.seq.size()<=size_t(k+par.bubble) &&
                        (o.depth>e.depth || (o.depth==e.depth && other/2<i))) {
                        if (e.depth<=o.depth*0.8f || (e.depth<=2.2f && e.depth<=o.depth)) bubble=true;
                    }
                    alternative=std::max(alternative,o.depth);
                }
                bool tip=!g.degree(q) && e.seq.size()<=size_t(k+par.tip) &&
                        (e.depth<=2.2f || e.depth<alternative*0.65f);
                if (tip || bubble) { remove[i]=1; break; }
            }
            if (!remove[i] && e.seq.size()<size_t(k+par.bubble)) {
                float alt[2]{};
                for (int side=0;side<2;++side) {
                    u32 p=side?e.b^1:e.a;
                    for (u32 j=g.offset[p];j<g.offset[p+1];++j)
                        if (g.arcs[j]/2!=i) alt[side]=std::max(alt[side],u[g.arcs[j]/2].depth);
                }
                float competing=std::min(alt[0],alt[1]);
                if (e.depth*3.8f<competing || (e.depth<2.1f && e.depth*2.1f<competing)) remove[i]=1;
            }
            nremove+=remove[i];
        }
        if (!nremove) break;
        size_t dst=0;
        for (size_t i=0;i<u.size();++i) if (!remove[i]) {
            if (dst!=i) u[dst]=std::move(u[i]);
            ++dst;
        }
        u.resize(dst); u=recompact(u,k);
    }
}
inline vector<Unitig> graph(const Bank& reads,const Params& par,u32 raw_count) {
    auto edges=count_pieces(reads,par,raw_count);
    report("k="+std::to_string(par.k)+" retained "+std::to_string(edges.size())+" distinct edges");
    u32 nodes=connect(edges,reads,par.k);
    auto u=condense(reads,edges,nodes,par.k);
    vector<Piece>().swap(edges);
    clean(u,par);
    report("k="+std::to_string(par.k)+" compacted to "+std::to_string(u.size())+" paths");
    return u;
}
} // namespace rw
