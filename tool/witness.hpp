#pragma once
#include "threading.hpp"
#include "spectrum.hpp"
#include "composition.hpp"

namespace rw {
struct Witness {
    u32 spans=0;
    u16 pair_span=0;
    u8 incoming=0,outgoing=0,all_in=0,all_out=0,split_in=0,split_out=0;
    u16 in_length=0,out_length=0,alt_in=0,alt_out=0;
    u8 allele_in=0,allele_out=0;
    void observe(int len) {
        u32 old=__atomic_load_n(&spans,__ATOMIC_RELAXED);
        while (true) {
            u32 a=old>>16,b=old&65535,v=std::min(len,65535);
            u32 update=(std::max(a,v)<<16)|std::max(b,std::min(a,v));
            if (update==old || __atomic_compare_exchange_n(&spans,&old,update,false,__ATOMIC_RELAXED,__ATOMIC_RELAXED)) break;
        }
    }
    static void longest(u16& current,u16 len) {
        u16 old=__atomic_load_n(&current,__ATOMIC_RELAXED);
        while (old<len && !__atomic_compare_exchange_n(&current,&old,len,false,__ATOMIC_RELAXED,__ATOMIC_RELAXED)) {}
    }
    void clip(bool in,bool varied,int length,int allele_support) {
        if (in) {increment(all_in);longest(in_length,std::min(65535,length));if(varied){increment(incoming);longest(alt_in,allele_support);}}
        else {increment(all_out);longest(out_length,std::min(65535,length));if(varied){increment(outgoing);longest(alt_out,allele_support);}}
    }
    static void increment(u8& count) {
        u8 c=__atomic_load_n(&count,__ATOMIC_RELAXED);
        while (c<255 && !__atomic_compare_exchange_n(&count,&c,u8(c+1),false,__ATOMIC_RELAXED,__ATOMIC_RELAXED)) {}
    }
};
struct ReadMap { u32 oriented=UINT32_MAX;int pos=0;u16 best=0,other=0; };
struct Overhang { u32 port,rid;int pos,step,len; };
inline string extend_tip(vector<Overhang>& reads_at_end,const Bank& reads) {
    string out;
    for (int i=0;i<100 && !reads_at_end.empty();++i) {
        int support[4]{},good[4]{};
        for (const auto& h:reads_at_end) if (i<h.len) {
            int p=h.pos+h.step*i;u8 b=Bank::get(reads.data(h.rid),p)^(h.step<0?3:0);
            auto* qual=reads.quality_data(h.rid);int q=qual?Bank::get(qual,p):3;
            ++support[b];good[b]+=(q>=2);
        }
        int best=std::max_element(support,support+4)-support,alt=0;
        for(int j=0;j<4;++j) if(j!=best)alt=std::max(alt,support[j]);
        if (!support[best] || (!good[best] && support[best]<2) || (alt && support[best]<4*alt)) break;
        out+=letters[best];
        size_t dst=0;
        for (auto h:reads_at_end) if (i+1<h.len &&
            (Bank::get(reads.data(h.rid),h.pos+h.step*i)^(h.step<0?3:0))==best) reads_at_end[dst++]=h;
        reads_at_end.resize(dst);
    }
    return out;
}
template<class F> inline int junction_count(const Spectrum& spectrum,int n,int pos,F base) {
    int left=std::max(0,pos-15),right=std::min(n-21,pos-5);
    if(right<left)return 0;
    int highest=0;u64 f=0,r=0;
    for(int j=left;j<right+21;++j) {
        u64 b=base(j);f=((f<<2)|b)&((u64(1)<<42)-1);r=(r>>2)|((b^3)<<40);
        if(j>=left+20 && (j==right+20 || (j-left-20)%5==0))highest=std::max(highest,spectrum(f,r));
    }
    return highest;
}
struct WitnessSites {
    struct Occurrences { SeedSite first;u32 extra=UINT32_MAX;u8 count=0; };
    struct Extra {SeedSite site;u32 next;};
    Table<Occurrences> table;
    vector<Extra> extra;
    WitnessSites(const vector<Unitig>& u,int k,int w) {
        vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
        for(u32 id=0;id<u.size();++id)if(u[id].seq.size()>=130) {
            seq.resize(u[id].seq.size());
            for(size_t i=0;i<seq.size();++i)seq[i]=base_code[(u8)u[id].seq[i]];
            sequence_seeds(seq,k,w,loc,seeds);
            for(const auto& a:seeds) {
                auto& v=table.get(a.key);SeedSite site{id*2+a.rev,a.pos};
                if(!v.count)v.first=site;
                else if(v.count<6) {extra.push_back({site,v.extra});v.extra=extra.size()-1;}
                if(v.count<7)++v.count;
            }
        }
    }
    template<class F> void each(u64 key,F fn)const {
        auto* v=table.find(key);if(!v || v->count>6)return;
        fn(v->first);
        for(u32 i=v->extra;i!=UINT32_MAX;i=extra[i].next)fn(extra[i].site);
    }
};
struct ExactBlock {u32 strand;int q,qe,t,te;};
inline void validate_short(vector<Unitig>& units,const Bank& reads,u32 count,const vector<Mate>& mates,const Spectrum& spectrum,
                           std::pair<int,int>* insert_range=nullptr) {
    constexpr int k=21,w=9,shortest=235;
    WitnessSites index(units,k,w);
    vector<u8> tips(2*units.size());
    {
        Topology g(units,renumber(units));
        for (u32 i=0;i<units.size();++i) {
            auto& e=units[i];
            tips[2*i]=!g.degree(e.a^1) && g.degree(e.a)==1;
            tips[2*i+1]=!g.degree(e.b) && g.degree(e.b^1)==1;
        }
    }
    vector<size_t> offsets(units.size()+1);
    for (size_t t=0;t<units.size();++t) offsets[t+1]=offsets[t]+(units[t].seq.size()>=shortest?units[t].seq.size():0);
    vector<Witness> stats(offsets.back());
    vector<ReadMap> mapping(mates.empty()?0:count);
    vector<vector<Overhang>> overhangs(omp_get_max_threads());
    #pragma omp parallel
    {
        vector<u8> seq; vector<u32> loc; vector<Seed> seeds;auto& ends=overhangs[omp_get_thread_num()];
        vector<ExactBlock> blocks;
        #pragma omp for schedule(dynamic,64)
        for (u32 rid=0;rid<count;++rid) {
            reads.decode(rid,seq);sequence_seeds(seq,k,w,loc,seeds);blocks.clear();
            int n=seq.size();ReadMap place;
            const auto* qual=reads.quality_data(rid);
            for(const auto& a:seeds) {
                index.each(a.key,[&](const SeedSite& v) {
                    u32 strand=v.oriented^a.rev,id=strand/2;bool rev=strand&1;
                    const auto& s=units[id].seq;int m=s.size(),q=a.pos,t=rev?m-k-v.pos:v.pos;
                    for(const auto& h:blocks)if(h.strand==strand && h.q<=q && h.qe>=q+k && h.t-h.q==t-q)return;
                    int qe=q+k,te=t+k;
                    while(q && t && seq[q-1]==oriented_base(s,rev,t-1)){--q;--t;}
                    while(qe<n && te<m && seq[qe]==oriented_base(s,rev,te)){++qe;++te;}
                    blocks.push_back({strand,q,qe,t,te});
                });
                if(blocks.size()>256)break;
            }
            for(const auto& h:blocks) {
                u32 id=h.strand/2;bool rev=h.strand&1;
                const auto& s=units[id].seq;int m=s.size();if(m<shortest)continue;
                int q=h.q,qe=h.qe,t=h.t,te=h.te;
                auto* x=stats.data()+offsets[id];x[rev?m-te:t].observe(qe-q);
                if(qe-q<28)continue;
                auto observe_clip=[&](int qa,int ta,int dir,int dest,bool incoming) {
                    int length=0,err=0;
                    for(int j=1;j<=19;++j) {
                        int p=qa+dir*j,z=ta+dir*j;
                        if(p<0||p>=n||z<0||z>=m)break;
                        ++length;err+=seq[p]!=oriented_base(s,rev,z);
                    }
                    bool varied=length<5 || err>=std::max(2,length/7);
                    int boundary=dir==1?qa:qa+1;
                    bool split=false,continuous=false;
                    for(const auto& a:blocks)if(a.strand!=h.strand || std::abs((a.t-a.q)-(t-q))>18) {
                        if(a.qe-a.q<23)continue;
                        if(a.q<=boundary-15 && a.qe>=boundary+15)continuous=true;
                        if(dir==1 && m-te>=12 && std::abs(a.q-boundary)<=7 && a.qe>=boundary+22 && a.t>=12)split=true;
                        if(dir==-1 && t>=12 && std::abs(a.qe-boundary)<=7 && a.q<=boundary-22 &&
                            int(units[a.strand/2].seq.size())-a.te>=12)split=true;
                    }
                    if(!varied && length>=10 && err<=1) {
                        int support=15,compared=0;
                        for(int start:{qa-14,qa-10,qa-6}) {
                            if(start<0 || start+21>n)continue;
                            u64 f=0,r=0;
                            for(int z=start;z<start+21;++z) {
                                u64 b=seq[z];f=(f<<2)|b;r=(r>>2)|((b^3)<<40);
                            }
                            support=std::min(support,spectrum(f,r));++compared;
                        }
                        if(compared>=2 && (support>=2 || continuous)) {
                            if(incoming)Witness::increment(x[dest].allele_in);
                            else Witness::increment(x[dest].allele_out);
                        }
                    }
                    if(split && !continuous) {
                        if(varied && qe-q>=36) {
                            if(incoming)Witness::increment(x[dest].split_in);
                            else Witness::increment(x[dest].split_out);
                        }
                        return;
                    }
                    int support=varied?junction_count(spectrum,n,qa,[&](int j){return seq[j];}):0;
                    if(continuous)support=std::max(support,2);
                    x[dest].clip(incoming,varied,qe-q,support);
                };
                if(q>=8 && t && (!qual || Bank::get(qual,q-1)>=2))
                    observe_clip(q-1,t-1,-1,rev?m-t:t-1,!rev);
                if(qe+8<=n && te<m && (!qual || Bank::get(qual,qe)>=2))
                    observe_clip(qe,te,1,rev?m-te-1:te,rev);
                if(qe-q>=36) {
                    if(q && !t && tips[id*2+rev])ends.push_back({id*2+rev,rid,q-1,-1,q});
                    if(qe<n && te==m && tips[id*2+!rev])ends.push_back({id*2+!rev,rid,qe,1,n-qe});
                    int pos=rev?m-1-t+q:t-q;u16 len=std::min(qe-q,65535);
                    if(h.strand==place.oriented && std::abs(pos-place.pos)<=6)place.best=std::max(place.best,len);
                    else if(len>place.best){place.other=place.best;place.best=len;place.pos=pos;place.oriented=h.strand;}
                    else place.other=std::max(place.other,len);
                }
            }
            if (!mapping.empty()) mapping[rid]=place;
        }
    }
    vector<int> inserts(4001);
    auto concordant=[&](const Mate& mate) {
        auto l=mapping[mate.first],r=mapping[mate.second];if (l.oriented&1) std::swap(l,r);
        int len=r.pos-l.pos+1;
        if (l.oriented>=UINT32_MAX-1 || (l.oriented&1) || (l.oriented^1)!=r.oriented ||
            l.best<l.other+12 || r.best<r.other+12 || len<80 || len>4000) len=0;
        return std::make_pair(l,len);
    };
    for (const auto& mate:mates) ++inserts[concordant(mate).second];
    int mapped_pairs=mates.size()-inserts[0];inserts[0]=0;
    if (mapped_pairs>=25) {
        std::partial_sum(inserts.begin(),inserts.end(),inserts.begin());
        int lo=std::lower_bound(inserts.begin(),inserts.end(),std::max(1,mapped_pairs/200))-inserts.begin()-12;
        int hi=std::lower_bound(inserts.begin(),inserts.end(),mapped_pairs-mapped_pairs/200)-inserts.begin()+12;
        if(insert_range)*insert_range={lo,hi};
        for (const auto& mate:mates) {
            auto [p,len]=concordant(mate);if (!len || len<lo || len>hi) continue;
            u32 id=p.oriented/2;
            int a=std::max(0,p.pos+6),b=std::min<int>(units[id].seq.size(),p.pos+len-6);
            if (b>a) {auto& v=stats[offsets[id]+a].pair_span;v=std::max<int>(v,b-a);}
        }
    }
    vector<vector<Overhang>> by_end(tips.size());
    for (const auto& bag:overhangs) for(auto h:bag)by_end[h.port].push_back(h);
    Composition comp(units);size_t taxon_cuts=0,draft_bases=0;
    for(const auto& path:units)draft_bases+=path.seq.size();
    double average_depth=double(reads.bases)/std::max<size_t>(1,draft_bases);
    // Sparse libraries seldom provide two long observations of an alternate flank.
    // Require them where either the local spectrum or the library depth permits it.
    int confirm_depth=std::clamp<int>(std::lround(57/std::max(1.,average_depth)),4,14);
    constexpr double threshold=2.5;
    vector<Unitig> result;
    size_t clipped=0,pairs=0,phases=0,added=0;
    for (size_t t=0;t<units.size();++t) {
        auto& u=units[t];int n=u.seq.size();
        u.blocked_ends|=(!tips[t*2])+2*(!tips[t*2+1]);
        if (n<shortest) {result.emplace_back(std::move(u));continue;}
        string left=reverse_complement(extend_tip(by_end[t*2],reads)),right=extend_tip(by_end[t*2+1],reads);
        added+=left.size()+right.size();
        auto* x=stats.data()+offsets[t];
        vector<std::array<int,3>> reach(n);
        int a=0,b=0,pair_end=0;
        for (int i=0;i<n;++i) {
            int vx=x[i].spans>>16,vy=x[i].spans&65535;
            if (vx) { int end=i+vx; b=std::max(b,std::min(a,end));a=std::max(a,end); }
            if (vy) b=std::max(b,i+vy);
            if (x[i].pair_span) pair_end=std::max(pair_end,i+x[i].pair_span);
            reach[i]={a,b,pair_end};
        }
        vector<int> cuts;
        int previous=-1;vector<int> variable,alleles;
        for (int i=22;i+22<n;++i) {
            auto in=x[i].incoming,out=x[i].outgoing;
            bool single=(in==1 && !out && x[i].in_length>=38) || (out==1 && !in && x[i].out_length>=38);
            if (single) {
                int orig=junction_count(spectrum,n,i,[&](int z){return base_code[(u8)u.seq[z]];});
                int alt=in?x[i].alt_in:x[i].alt_out;
                single=orig<=1 && (alt>=2 || (i>=245 && n-i>=245));
            }
            if ((std::max(in,out)>=2 || single) && std::max(in,out)>2*std::min(in,out) &&
                reach[i-21][1]<i+22 && reach[i-21][2]<i+22) {
                cuts.push_back(i); ++clipped;
            }
            if((out || x[i].split_out) && reach[i-22][1]<i+23 && reach[i-22][2]<i+23) {
                for(int p=i-5;p<=i+4;++p) {
                    if(!(x[p].incoming || x[p].split_in))continue;
                    auto span=reach[std::max(0,std::min(i,p)-21)];
                    if(std::max(span[1],span[2])>=std::max(i,p)+22)continue;
                    int local=junction_count(spectrum,n,i,[&](int z){return base_code[(u8)u.seq[z]];});
                    int independent=x[p].incoming+out;
                    if((local<=2 && independent) || (independent>=3 && local<=5) ||
                       (local<=1 && x[p].split_in+x[i].split_out>=3)) {
                        cuts.push_back((i+p+1)/2);++clipped;break;
                    }
                }
            }
            int j=i-20;
            if(x[j].allele_in)alleles.push_back(j);
            if(x[i].allele_out) {
                for(auto it=alleles.rbegin();it!=alleles.rend();++it) {
                    int l=*it,d=i-l;
                    if(d>650)break;
                    if(std::max(reach[l][0],reach[l][2])>=i+1)continue;
                    int from_left=x[l].in_length,from_right=x[i].out_length;
                    if(from_left+from_right<d+28 || std::min(from_left,from_right)<std::min(50,d/2))continue;
                    if(x[l].allele_in+x[i].allele_out<3 && std::max(from_left,from_right)<d)continue;
                    cuts.push_back((l+i+1)/2);++phases;break;
                }
            }
            if (x[j].all_in) variable.push_back(j);
            if (x[i].all_out && !variable.empty()) {
                for (int z=int(variable.size())-1;z>=0 && z+16>=int(variable.size());--z) {
                    int l=variable[z],d=i-l;
                    if (d>650) break;
                    if (reach[l][0]>=i+1) continue;
                    bool from_left=x[l].in_length>=d+2,from_right=x[i].out_length>=d+2;
                    bool opposed=(from_left && from_right) ||
                        (from_left && x[i].all_out>=2 && x[i].out_length>=d/2) ||
                        (from_right && x[l].all_in>=2 && x[l].in_length>=d/2);
                    if (opposed) {
                        int depth=junction_count(spectrum,n,l,[&](int z){return base_code[(u8)u.seq[z]];});
                        if(depth>=6 && (reach[l][2]>=i+1 || x[l].all_in<2 || x[i].all_out<2))continue;
                        cuts.push_back((l+i+1)/2);++phases;break;
                    }
                }
            }
            if (x[j].incoming>2*x[j].outgoing) previous=j;
            if (out>2*in && previous>=0 && i-previous<=1000) {
                int confidence=x[previous].incoming+out;
                auto r=reach[std::max(0,previous-5)];
                if (std::max(r[0],r[2])<i+6 && (confidence>=4 || (confidence>=2 && i-previous<160))) {
                    int depth=junction_count(spectrum,n,previous,[&](int z){return base_code[(u8)u.seq[z]];});
                    if(depth<6 || (x[previous].incoming>=2 && out>=2)) {
                        cuts.push_back((i+previous+1)/2);++pairs;previous=-1;
                    }
                }
            }
        }
        if(comp.k && n>=350) {
            auto profile=comp.prefix(u.seq);
            vector<std::pair<double,int>> candidates;
            vector<int> diverse;
            for(int i=120;i+120<n;++i) {
                int start=i-21;
                if(x[start].incoming || x[start].allele_in || x[start].split_in)diverse.push_back(start);
                if(x[i].outgoing || x[i].allele_out || x[i].split_out) {
                    for(auto it=diverse.rbegin();it!=diverse.rend();++it) {
                        int l=*it,d=i-l;if(d>580)break;
                        auto span=reach[l-4];
                        if(std::max(span[0],span[2])>=i+5)continue;
                        int trusted=(x[l].incoming || x[l].allele_in)+(x[i].outgoing || x[i].allele_out);
                        int left_length=x[l].in_length,right_length=x[i].out_length;
                        if(!trusted || std::min(left_length,right_length)<32)continue;
                        if(average_depth>=12 && left_length+right_length<d+24)continue;
                        double difference=comp.disagreement(profile,n,l,i);
                        if(difference<threshold+(trusted==1?2:0))continue;
                        auto base=[&](int z){return base_code[(u8)u.seq[z]];};
                        int depth=std::max(junction_count(spectrum,n,l,base),junction_count(spectrum,n,i,base));
                        if(depth>=confirm_depth && (std::max(left_length,right_length)<d+6 ||
                            x[l].incoming+x[l].allele_in<2 || x[i].outgoing+x[i].allele_out<2))continue;
                        candidates.emplace_back(difference+8+trusted,(i+l+1)/2);
                    }
                }
                if(reach[i-22][1]>=i+23 || reach[i-22][2]>=i+23)continue;
                int evidence=x[i].incoming+x[i].outgoing+x[i].split_in+x[i].split_out;
                if(!evidence && i%12)continue;
                double score=comp.disagreement(profile,n,i,i);
                if(score<(evidence?threshold:threshold*1.8))continue;
                int copies=junction_count(spectrum,n,i,[&](int z){return base_code[(u8)u.seq[z]];});
                if(copies>1 && (!evidence || copies>2))continue;
                candidates.emplace_back(score+(evidence?10:0),i);
            }
            std::sort(candidates.rbegin(),candidates.rend());
            for(auto candidate:candidates) {
                int p=candidate.second;bool near=false;
                for(int alt:cuts)if(std::abs(p-alt)<160){near=true;break;}
                if(!near){cuts.push_back(p);++taxon_cuts;}
            }
        }
        if (cuts.empty()) {
            if (!left.empty() || !right.empty()) u.seq=left+u.seq+right;
            result.emplace_back(std::move(u));continue;
        }
        std::sort(cuts.begin(),cuts.end());
        int start=0;
        auto emit=[&](int end) {
            if (end-start>=120) {
                Unitig f;f.depth=u.depth;
                f.blocked_ends=(start?1:u.blocked_ends&1)|(end<n?2:u.blocked_ends&2);
                if (!start) f.seq=left;
                f.seq.append(u.seq,start,end-start);
                if (end==n) f.seq+=right;
                result.emplace_back(std::move(f));
            }
            start=end;
        };
        for (int pos:cuts) if (pos>start+4) emit(pos);
        emit(n);
    }
    units=std::move(result);
    report("Split "+std::to_string(taxon_cuts)+" weak junctions between divergent sequence profiles");
    report("Mates placed "+std::to_string(mapped_pairs)+" templates, extended tips by "+std::to_string(added)+" bases");
    report("Split at "+std::to_string(clipped)+" weak extensions and "+std::to_string(pairs)+" unbridged branch pairs and "+std::to_string(phases)+" discordant allele pairs");
}
} // namespace rw
