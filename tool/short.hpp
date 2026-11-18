#pragma once
#include "graph.hpp"
#include "overlap.hpp"
#include "links.hpp"
#include "finish_long.hpp"

namespace rw {
struct Pair {
    string left,right,ql,qr;
};
struct Overlapper {
    std::array<u32,512> tags{};
    std::array<int,512> positions{};
    vector<u8> votes;
    string rev,rqual,merged,quality;
    void merge(Pair& r) {
        int n=r.left.size(),m=r.right.size();
        if (std::min(n,m)<18 || std::max(n,m)>4096) return;
        rev=reverse_complement(r.right);
        rqual.assign(r.qr.rbegin(),r.qr.rend());
        constexpr u32 mask=(1<<20)-1;
        // Two adjacent positions are not independent overlap evidence. Stagger the query seeds.
        tags.fill(UINT32_MAX); u32 word=0; int run=0;
        for (int i=0;i<n;++i) {
            u8 b=base_code[(u8)r.left[i]];
            if (b>=4) { run=0; word=0; continue; }
            word=((word<<2)|b)&mask; ++run;
            if (run>=10) {
                u32 slot=(word*2654435761U)>>23;
                tags[slot]=word; positions[slot]=i;
            }
        }
        votes.assign(n+m+1,0); word=0; run=0;
        for (int i=0;i<m;++i) {
            u8 b=base_code[(u8)rev[i]];
            if (b>=4) { run=0; word=0; continue; }
            word=((word<<2)|b)&mask; ++run;
            if (run>=10 && !(i&3)) {
                u32 slot=(word*2654435761U)>>23;
                if (tags[slot]==word) {
                    u8& v=votes[m+positions[slot]-i]; if (v<255) ++v;
                }
            }
        }
        int best=-1,second=-1,bestd=0;
        for (int d=18-m;d<=n-18;++d) {
            int hits=votes[m+d];
            if (hits<1) continue;
            int lo=std::max(0,d),hi=std::min(n,d+m),over=hi-lo;
            int allowance=std::max(2,over/9),err=0,penalty=0,valid=over;
            for (int p=lo;p<hi;++p) {
                int a=base_code[(u8)r.left[p]],b=base_code[(u8)rev[p-d]];
                if(a>=4 || b>=4){--valid;continue;}
                if (a!=b) {
                    penalty+=std::min(12,std::max(3,(std::min(r.ql[p],rqual[p-d])-33)/3));
                    if (++err>allowance) break;
                }
            }
            int score=valid*2-err*2-penalty;
            if (valid<18 || err>std::max(2,valid/9) || score<29) continue;
            if (score>best) { second=best; best=score; bestd=d; }
            else second=std::max(second,score);
        }
        if (best<0 || (second>=0 && second+12>=best)) return;
        int len=bestd+m;
        merged.resize(len); quality.resize(len);
        for (int p=0;p<len;++p) {
            if (p<bestd) { merged[p]=r.left[p]; quality[p]=r.ql[p]; continue; }
            if (p>=n) { merged[p]=rev[p-bestd]; quality[p]=rqual[p-bestd]; continue; }
            int j=p-bestd; int a=r.ql[p]-33,b=rqual[j]-33;
            if (base_code[(u8)r.left[p]]==base_code[(u8)rev[j]]) {
                merged[p]=r.left[p];
                quality[p]=char(33+std::min(41,std::max(a,b)+std::min(a,b)/2));
            } else {
                bool left=(a>=b && base_code[(u8)r.left[p]]!=4) || base_code[(u8)rev[j]]==4;
                merged[p]=left?r.left[p]:rev[j]; quality[p]=char(33+std::max(3,std::abs(a-b)));
            }
        }
        r.left.swap(merged); r.ql.swap(quality); r.right.clear(); r.qr.clear();
    }
};

inline void load_short(Bank& bank,const vector<Sample>& samples,vector<Mate>* mates=nullptr) {
    size_t pairs=0,joined=0;string short_input;
    for (auto& s:samples) if (s.tech=="illumina") {
        if (s.files.size()!=2) throw std::runtime_error("Illumina input requires R1 and R2");
        Input left(s.files[0]),right(s.files[1]);
        vector<Pair> batch(8192);
        while (true) {
            auto read_side=[&](bool first) {
                size_t n=0;
                for(;n<batch.size();++n) {
                    auto& r=batch[n];
                    if(first ? !left.next(r.left,r.ql) : !right.next(r.right,r.qr))break;
                }
                return n;
            };
            size_t n=0,m=0;
            if(omp_get_max_threads()>1) {
                auto first=std::async(std::launch::async,read_side,true);
                m=read_side(false);n=first.get();
            } else {n=read_side(true);m=read_side(false);}
            if(n!=m) throw std::runtime_error("Mates have different record counts");
            if (!n) break;
            #pragma omp parallel
            {
                Overlapper scanner;
                #pragma omp for schedule(static)
                for (size_t i=0;i<n;++i) scanner.merge(batch[i]);
            }
            for (size_t i=0;i<n;++i) {
                auto& r=batch[i];
                u32 a=bank.size();
                add_segments(bank,r.left,r.ql,25,true);
                u32 b=bank.size();
                if (!r.right.empty()) {
                    add_segments(bank,r.right,r.qr,25,true);
                    if (mates && b==a+1 && bank.size()==b+1) mates->push_back({a,b});
                } else ++joined;
                if(!bank.size()) {
                    retain_longest_run(r.left,short_input);
                    retain_longest_run(r.right,short_input);
                }
            }
            pairs+=n;
        }
    }
    if (pairs) report("Merged "+std::to_string(joined)+" of "+std::to_string(pairs)+" read pairs");
    if(!bank.size() && !short_input.empty())bank.add(short_input);
}
inline void deduplicate_templates(Bank& reads,vector<Mate>& mates) {
    struct Fingerprint {u64 key;u32 score;};
    struct Template {u64 key;u32 a,b,score;};
    vector<Fingerprint> fingerprints(reads.size());
    #pragma omp parallel for schedule(static)
    for(u32 rid=0;rid<reads.size();++rid) {
        const u8* data=reads.data(rid);const u8* q=reads.quality_data(rid);
        u32 len=reads.reads[rid].len,score=0;u64 f=0,r=0;
        for(u32 i=0;i<len;++i) {
            f=f*prime+Bank::get(data,i)+1;
            r=r*prime+(Bank::get(data,len-1-i)^3)+1;
            score+=q?Bank::get(q,i):3;
        }
        fingerprints[rid]={mix(std::min(f,r)^mix(len)),score};
    }
    vector<u8> paired(reads.size()),keep(reads.size(),1);
    vector<Template> templates;templates.reserve(reads.size()-mates.size());
    for(auto m:mates) {
        paired[m.first]=paired[m.second]=1;
        auto a=fingerprints[m.first],b=fingerprints[m.second];
        u64 key=mix(std::min(a.key,b.key)+17*std::max(a.key,b.key));
        templates.push_back({key,m.first,m.second,a.score+b.score});
    }
    for(u32 i=0;i<reads.size();++i)if(!paired[i])
        templates.push_back({fingerprints[i].key,i,UINT32_MAX,fingerprints[i].score});
    std::sort(templates.begin(),templates.end(),[](auto a,auto b) {
        if(a.key!=b.key)return a.key<b.key;
        return a.score!=b.score?a.score>b.score:a.a<b.a;
    });
    auto equal_reads=[&](u32 a,u32 b,bool reverse) {
        u32 n=reads.reads[a].len;if(n!=reads.reads[b].len)return false;
        const auto* x=reads.data(a);const auto* y=reads.data(b);
        if(!reverse)return !std::memcmp(x,y,(n+3)/4);
        for(u32 p=0;p<n;++p)if(Bank::get(x,p)!=(Bank::get(y,n-1-p)^3))return false;
        return true;
    };
    size_t removed=0;
    for(size_t i=0;i<templates.size();) {
        size_t j=i+1;auto first=templates[i];
        while(j<templates.size() && templates[j].key==first.key) {
            auto t=templates[j++];
            if((first.b==UINT32_MAX)!=(t.b==UINT32_MAX))continue;
            bool match=false;
            for(bool reverse:{false,true}) {
                if(first.b==UINT32_MAX)match=equal_reads(first.a,t.a,reverse);
                else match=(equal_reads(first.a,t.a,reverse) && equal_reads(first.b,t.b,reverse)) ||
                           (equal_reads(first.a,t.b,reverse) && equal_reads(first.b,t.a,reverse));
                if(match)break;
            }
            if(!match)continue;
            keep[t.a]=0;if(t.b!=UINT32_MAX)keep[t.b]=0;++removed;
        }
        i=j;
    }
    if(!removed)return;
    vector<u32> ids(reads.size());size_t dst=0;reads.bases=0;
    for(u32 i=0;i<reads.size();++i)if(keep[i]) {
        ids[i]=dst;reads.reads[dst++]=reads.reads[i];reads.bases+=reads.reads[i].len;
    }
    reads.reads.resize(dst);dst=0;
    for(auto m:mates)if(keep[m.first])mates[dst++]={ids[m.first],ids[m.second]};
    mates.resize(dst);report("Collapsed "+std::to_string(removed)+" duplicate templates");
}
inline vector<Unitig> short_graph(Bank& bank,Params& par,const Bank& raw,const vector<Mate>& mates,
                                  vector<Unitig>& backup) {
    u32 original=bank.size();
    if(!original)return {};
    auto seeds=low_depth_paths(bank,27);
    par.minimum=2;par.adaptive=true;par.carry_weight=2;
    vector<Unitig> u;
    vector<u32> lengths;
    for(size_t i=0;i<bank.size();i+=std::max<size_t>(1,bank.size()/20000)) {
        lengths.push_back(bank.reads[i].len);
    }
    std::sort(lengths.begin(),lengths.end());
    int typical=lengths[lengths.size()*3/4];
    vector<int> stages;
    if(typical>=125)stages={61,109};
    else if(typical>=75)stages={35,std::min(79,((typical-14)/2)*2+1)};
    else stages={std::max(19,((typical-10)/2)*2+1)};
    for(size_t j=0;j<stages.size();++j) {
        bank.truncate(original);
        Params next=par;next.k=stages[j];next.w=next.k<35?7:next.k<80?11:15;
        if(!j)for(const auto& s:seeds)if(s.size()>=size_t(next.k+next.w))bank.add(s);
        for(const auto& e:u)if(e.seq.size()>=size_t(next.k+next.w) && (e.depth>1.2 || e.seq.size()>=180))bank.add(e.seq);
        auto extended=graph(bank,next,original);
        if(extended.empty() && !u.empty())break;
        if(j+1==stages.size() && !u.empty()) {
            trim_shared(u,par.k,480);
            for(auto& e:u)if(e.seq.size()>=360)backup.emplace_back(std::move(e));
        }
        u=std::move(extended);par=next;
    }
    for(auto& s:seeds)if(s.size()>=360) {
        Unitig e;e.depth=1;e.seq=std::move(s);backup.emplace_back(std::move(e));
    }
    bank.truncate(original);
    span_repeats(u,par.k,bank,original,3,&raw,&mates);
    join_dead_ends(u,bank,original);
    trim_shared(u,par.k,510);
    if(u.empty()) {
        Unitig e;e.b=2;e.seq=longest_read(bank);u.push_back(std::move(e));
    }
    return u;
}
} // namespace rw
