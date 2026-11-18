#pragma once
#include "threading.hpp"

namespace rw {
struct RepeatJob {
    int center=-1,span=0;
    vector<u32> left,right;
    vector<u32> counts;
};
struct FlankMark {
    u32 job=UINT32_MAX;
    int coord=0;
    u8 branch=0,side=0,rev=0;
};
struct FlankHit { u32 job;int diagonal;u8 branch,side,rev; };
inline void replace_source(vector<Unitig>& u,u32 arc,u32 p) {
    if (arc&1) u[arc/2].b=p^1;else u[arc/2].a=p;
}
inline void replace_target(vector<Unitig>& u,u32 arc,u32 p) { replace_source(u,arc^1,p^1); }
inline void paired_flank_votes(vector<RepeatJob>& jobs,const Table<FlankMark>& index,int sk,int w,
                               const Bank& bank,const vector<Mate>& pairs) {
    struct EndHit {u32 job;int value;u8 branch,side,mate;};
    #pragma omp parallel
    {
        vector<u8> bases;vector<u32> pos;vector<Seed> seeds;vector<EndHit> hits,clusters;
        vector<u32> voted;
        #pragma omp for schedule(dynamic,32)
        for(size_t p=0;p<pairs.size();++p) {
            auto pair=pairs[p];hits.clear();
            for(int mate=0;mate<2;++mate) {
                u32 id=mate?pair.second:pair.first;
                bank.decode(id,bases);sequence_seeds(bases,sk,w,pos,seeds);
                for(const auto& a:seeds) {
                    const auto* m=index.find(a.key);
                    if(!m || m->job>=UINT32_MAX-1 || (a.rev^m->rev)!=m->side)continue;
                    int value=m->side?int(a.pos)+sk+m->coord:int(a.pos)-m->coord;
                    hits.push_back({m->job,value,m->branch,m->side,u8(mate)});
                }
            }
            if(hits.size()<4)continue;
            std::sort(hits.begin(),hits.end(),[](auto a,auto b) {
                if(a.job!=b.job)return a.job<b.job;
                if(a.mate!=b.mate)return a.mate<b.mate;
                if(a.side!=b.side)return a.side<b.side;
                if(a.branch!=b.branch)return a.branch<b.branch;
                return a.value<b.value;
            });
            for(size_t i=0;i<hits.size();) {
                size_t end=i+1;while(end<hits.size() && hits[end].job==hits[i].job)++end;
                clusters.clear();voted.clear();
                for(size_t first=i;first<end;) {
                    size_t j=first+1;auto h=hits[first];
                    while(j<end && hits[j].mate==h.mate && hits[j].side==h.side && hits[j].branch==h.branch &&
                          hits[j].value-h.value<=6)++j;
                    if(j-first>=2)clusters.push_back(hits[(first+j)/2]);
                    first=j;
                }
                auto& job=jobs[hits[i].job];
                int n=bank.reads[pair.first].len,m=bank.reads[pair.second].len;
                for(auto l:clusters)if(!l.side)for(auto r:clusters)if(r.side && r.mate!=l.mate) {
                    int insert=l.value+r.value;
                    if(insert<std::max(n,m)-6 || insert>std::max(1200,4*(n+m)))continue;
                    u32 ix=l.branch*job.right.size()+r.branch;
                    if(std::find(voted.begin(),voted.end(),ix)==voted.end()) {
                        voted.push_back(ix);
                        __atomic_fetch_add(&job.counts[ix],1,__ATOMIC_RELAXED);
                    }
                }
                i=end;
            }
        }
    }
}
inline size_t span_repeats(vector<Unitig>& u,int k,const Bank& reads,u32 original,int min_support=3,
                           const Bank* paired_reads=nullptr,const vector<Mate>* pairs=nullptr) {
    if (u.empty()) return 0;
    u32 nodes=renumber(u);Topology graph(u,nodes);vector<RepeatJob> jobs;
    auto candidate=[&](int center,u32 a,u32 b,int span) {
        int degree=graph.degree(a^1);
        if (degree<2 || degree>8 || graph.degree(b)!=u32(degree)) return;
        RepeatJob job;job.center=center;job.span=span;
        for (int side=0;side<2;++side) {
            u32 p=side?b:(a^1);
            for (u32 i=graph.offset[p];i<graph.offset[p+1];++i) {
                u32 arc=graph.arcs[i]^(side?0:1);
                if (int(arc/2)==center || u[arc/2].seq.size()<size_t(k+45)) return;
                (side?job.right:job.left).push_back(arc);
            }
        }
        job.counts.resize(degree*degree); jobs.emplace_back(std::move(job));
    };
    for (u32 id=0;id<nodes;++id) candidate(-1,2*id,2*id,k);
    for (size_t i=0;i<u.size();++i) {
        auto& e=u[i];
        if (graph.degree(e.a)==1 && graph.degree(e.b^1)==1 && e.a/2!=e.b/2 && e.seq.size()<150000)
            candidate(i,e.a,e.b,e.seq.size());
    }
    if (jobs.empty()) return 0;
    constexpr int sk=23,w=11;
    Table<FlankMark> index;
    vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
    for (u32 j=0;j<jobs.size();++j) {
        auto& job=jobs[j];
        for (int side=0;side<2;++side) {
            const auto& arcs=side?job.right:job.left;
            for (u32 t=0;t<arcs.size();++t) {
                u32 arc=arcs[t];const auto& s=u[arc/2].seq;int len=s.size();
                int lo=side?k:std::max(0,len-k-260),hi=side?std::min(len,k+260):len-k;
                seq.resize(hi-lo);
                for (int p=lo;p<hi;++p) seq[p-lo]=(arc&1)?(base_code[(u8)s[len-1-p]]^3):base_code[(u8)s[p]];
                sequence_seeds(seq,sk,w,loc,seeds);
                for (const auto& a:seeds) {
                    auto& v=index.get(a.key);
                    int coord=(side?job.span-k:k-len)+lo+a.pos;
                    if (v.job==UINT32_MAX) v={j,coord,(u8)t,(u8)side,(u8)a.rev};
                    else if (v.job!=j || v.coord!=coord || v.branch!=t || v.side!=side) v.job=UINT32_MAX-1;
                }
            }
        }
    }
    #pragma omp parallel
    {
        vector<u8> bases;vector<u32> positions;vector<Seed> marks;vector<FlankHit> hits;
        struct Vote {int diag,branch,side,rev,support;};
        vector<Vote> clusters;vector<u32> voted;
        #pragma omp for schedule(dynamic,16)
        for (u32 rid=0;rid<original;++rid) {
            if(reads.reads[rid].len<u32(k+2*sk))continue;
            reads.decode(rid,bases);sequence_seeds(bases,sk,w,positions,marks);hits.clear();
            for (const auto& a:marks) {
                const auto* m=index.find(a.key); if (!m || m->job>=UINT32_MAX-1) continue;
                bool rev=a.rev^m->rev;
                int q=rev?int(bases.size())-int(a.pos)-sk:int(a.pos);
                hits.push_back({m->job,q-m->coord,m->branch,m->side,(u8)rev});
            }
            if (hits.size()<4) continue;
            std::sort(hits.begin(),hits.end(),[](const FlankHit& a,const FlankHit& b){
                if (a.job!=b.job) return a.job<b.job;
                if (a.side!=b.side) return a.side<b.side;
                if (a.rev!=b.rev) return a.rev<b.rev;
                if (a.branch!=b.branch) return a.branch<b.branch;
                return a.diagonal<b.diagonal;
            });
            for (size_t first=0;first<hits.size();) {
                size_t end=first+1;while(end<hits.size() && hits[end].job==hits[first].job) ++end;
                auto& job=jobs[hits[first].job];clusters.clear();voted.clear();
                for (size_t i=first;i<end;) {
                    auto h=hits[i];size_t j=i+1;
                    while (j<end && hits[j].side==h.side && hits[j].rev==h.rev &&
                        hits[j].branch==h.branch && hits[j].diagonal-h.diagonal<=18) ++j;
                    if (j-i>=2) clusters.push_back({hits[(i+j)/2].diagonal,h.branch,h.side,h.rev,int(j-i)});
                    i=j;
                }
                for (const auto& l:clusters) if (!l.side) for (const auto& r:clusters) {
                    if (!r.side || l.rev!=r.rev || std::abs(l.diag-r.diag)>std::max(12,job.span/30)) continue;
                    u32 pair=l.branch*job.right.size()+r.branch;
                    if (std::find(voted.begin(),voted.end(),pair)==voted.end()) {
                        voted.push_back(pair);
                        __atomic_fetch_add(&job.counts[pair],1,__ATOMIC_RELAXED);
                    }
                }
                first=end;
            }
        }
    }
    if(paired_reads && pairs && !pairs->empty())paired_flank_votes(jobs,index,sk,w,*paired_reads,*pairs);
    size_t resolved=0;
    vector<u8> touched(nodes),removed(u.size());
    for (auto& job:jobs) {
        auto left=target(u,job.left.front())/2,right=source(u,job.right.front())/2;
        if (left>=touched.size() || right>=touched.size() || touched[left] || touched[right]) continue;
        bool intact=true;
        for(u32 arc:job.left)intact&=(target(u,arc)/2==left);
        for(u32 arc:job.right)intact&=(source(u,arc)/2==right);
        if(!intact)continue;
        size_t degree=job.left.size();vector<int> match(degree,-1);vector<u8> used(degree);
        bool valid=true;
        for (size_t l=0;l<degree && valid;++l) {
            size_t best=0;
            for (size_t r=1;r<degree;++r) if (job.counts[l*degree+r]>job.counts[l*degree+best]) best=r;
            u32 n=job.counts[l*degree+best],alt=0;
            for (size_t i=0;i<degree;++i) {
                if (i!=l) alt=std::max(alt,job.counts[i*degree+best]);
                if (i!=best) alt=std::max(alt,job.counts[l*degree+i]);
            }
            if (n<u32(min_support) || n<6*alt || used[best]) valid=false;
            else { match[l]=best;used[best]=1; }
        }
        if (!valid) continue;
        touched[left]=touched[right]=1;
        for (size_t l=0;l<degree;++l) {
            u32 a=2*nodes++,b=a;
            if (job.center>=0) {
                b=2*nodes++;
                Unitig copy=u[job.center];copy.a=a;copy.b=b; copy.circular=false;
                copy.depth/=degree;
                u.emplace_back(std::move(copy));removed.push_back(0);
            }
            replace_target(u,job.left[l],a);replace_source(u,job.right[match[l]],b);
        }
        if (job.center>=0) removed[job.center]=1;
        ++resolved;
    }
    if (resolved) {
        size_t dst=0;
        for (size_t i=0;i<u.size();++i) if (!removed[i]) {if(i!=dst)u[dst]=std::move(u[i]);++dst;}
        u.resize(dst);u=recompact(u,k);
    }
    report("Molecule evidence resolved "+std::to_string(resolved)+" of "+std::to_string(jobs.size())+" repeat junctions");
    return resolved;
}
struct NovelInterval { u32 rid,start,end;float rank; };
inline void missing_intervals(const vector<Seed>& seeds,const Table<u8>& known,int len,vector<std::pair<int,int>>& gaps) {
    constexpr int k=23;
    gaps.clear();
    int represented=0,first=-1,last=-1,nhit=0;
    auto close=[&] {
        if (nhit>=3 && last-first>=10) {
            if (first-represented>=350) gaps.emplace_back(represented,first);
            represented=last+k;
        }
    };
    for (const auto& s:seeds) if (known.find(s.key)) {
        if (int(s.pos)-last>240 || first<0) {close();first=s.pos;nhit=0;}
        last=s.pos;++nhit;
    }
    close();
    if (len-represented>=350) gaps.emplace_back(represented,len);
}
inline vector<std::pair<int,int>> placed_parts(const vector<u8>& seq,const TargetIndex& index,
                                                 const vector<Unitig>& u) {
    vector<u32> loc;vector<Seed> seeds;vector<AnchorHit> hits;
    sequence_seeds(seq,index.k,index.w,loc,seeds);
    for (const auto& a:seeds) {
        auto* v=index.sites.find(a.key);
        if(!v || v->oriented>=UINT32_MAX-1)continue;
        u32 strand=v->oriented^a.rev;
        u32 t=(strand&1)?u[strand/2].seq.size()-index.k-v->pos:v->pos;
        hits.push_back({a.pos,t,strand});
    }
    std::sort(hits.begin(),hits.end(),[](auto a,auto b) {
        return a.oriented!=b.oriented?a.oriented<b.oriented:a.read_pos<b.read_pos;
    });
    vector<std::pair<int,int>> intervals;
    for(size_t i=0;i<hits.size();) {
        size_t j=i+1;
        while(j<hits.size() && hits[j].oriented==hits[i].oriented) {
            int q=hits[j].read_pos-hits[j-1].read_pos,t=int(hits[j].ref_pos)-int(hits[j-1].ref_pos);
            if(t<=0 || std::max(t,q)>380 || std::abs(t-q)>std::max(7,std::max(t,q)/6))break;
            ++j;
        }
        if(j-i>=3 && hits[j-1].read_pos-hits[i].read_pos>=35)
            intervals.emplace_back(hits[i].read_pos,hits[j-1].read_pos+index.k);
        i=j;
    }
    std::sort(intervals.begin(),intervals.end());
    return intervals;
}
inline void recover_long(vector<Unitig>& u,const Bank& corrected,const Bank& raw,const vector<u32>& ids,
                         vector<Unitig>* backup=nullptr) {
    constexpr int k=23,w=13;
    Table<u8> known;
    vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
    auto index_seq=[&](const string& s) {
        seq.resize(s.size());for(size_t i=0;i<s.size();++i)seq[i]=base_code[(u8)s[i]];
        sequence_seeds(seq,k,w,loc,seeds);
        for(const auto& a:seeds)known.get(a.key)=1;
    };
    for (const auto& e:u) if (e.seq.size()>=350) index_seq(e.seq);
    if(backup) {
        std::sort(backup->begin(),backup->end(),[](const auto& a,const auto& b){return a.seq.size()>b.seq.size();});
        vector<std::pair<int,int>> missing;
        for(const auto& e:*backup)if(e.seq.size()>=365) {
            seq.resize(e.seq.size());for(size_t i=0;i<seq.size();++i)seq[i]=base_code[(u8)e.seq[i]];
            sequence_seeds(seq,k,w,loc,seeds);missing_intervals(seeds,known,seq.size(),missing);
            for(auto g:missing)if(g.second-g.first>=350) {
                Unitig extra;extra.depth=e.depth;
                int lo=std::max(0,g.first-12),hi=std::min<int>(e.seq.size(),g.second+12);
                extra.seq=e.seq.substr(lo,hi-lo);index_seq(extra.seq);u.emplace_back(std::move(extra));
            }
        }
        vector<Unitig>().swap(*backup);
    }
    vector<vector<NovelInterval>> local(omp_get_max_threads());
    #pragma omp parallel
    {
        vector<u8> b;vector<u32> pos;vector<Seed> list;vector<std::pair<int,int>> gaps;
        auto& out=local[omp_get_thread_num()];
        #pragma omp for schedule(dynamic,16)
        for (u32 i=0;i<ids.size();++i) {
            corrected.decode(i,b);sequence_seeds(b,k,w,pos,list);
            missing_intervals(list,known,b.size(),gaps);
            for (auto g:gaps) {
                int len=g.second-g.first;float q=raw.reads[ids[i]].quality;
                if (len<370 || (q<10 && len<1500)) continue;
                float rank=q+1.5f*std::min(5.0f,std::log2(len/350.f));
                out.push_back({i,(u32)g.first,(u32)g.second,rank});
            }
        }
    }
    vector<NovelInterval> candidates;
    for(auto& part:local)candidates.insert(candidates.end(),part.begin(),part.end());
    std::sort(candidates.begin(),candidates.end(),[](auto a,auto b){
        if (a.rank!=b.rank) return a.rank>b.rank;
        return a.rid!=b.rid?a.rid<b.rid:a.start<b.start;
    });
    std::unique_ptr<TargetIndex> sensitive;
    if (!candidates.empty()) sensitive=std::make_unique<TargetIndex>(u,17,9,300);
    size_t added=0,bases=0;
    vector<std::pair<int,int>> gaps;
    for (const auto& v:candidates) {
        string s=corrected.slice(v.rid,v.start,v.end-v.start);
        seq.resize(s.size());for(size_t i=0;i<s.size();++i)seq[i]=base_code[(u8)s[i]];
        sequence_seeds(seq,k,w,loc,seeds);missing_intervals(seeds,known,s.size(),gaps);
        if (!gaps.empty() && raw.reads[ids[v.rid]].quality<17) {
            auto seen=placed_parts(seq,*sensitive,u);
            vector<std::pair<int,int>> remaining;
            for(auto g:gaps) {
                int left=g.first;
                for(auto range:seen) {
                    if(range.second<=left)continue;
                    if(range.first>=g.second)break;
                    if(range.first-left>=370)remaining.emplace_back(left,range.first);
                    left=std::max(left,range.second);
                }
                if(g.second-left>=370)remaining.emplace_back(left,g.second);
            }
            gaps=std::move(remaining);
        }
        for (auto g:gaps) if (g.second-g.first>=370) {
            Unitig e;e.seq=s.substr(g.first,g.second-g.first);e.depth=1;index_seq(e.seq);
            bases+=e.seq.size();++added;u.emplace_back(std::move(e));
        }
    }
    report("Recovered "+std::to_string(bases)+" additional compressed bases in "+std::to_string(added)+" molecule intervals");
}
} // namespace rw
