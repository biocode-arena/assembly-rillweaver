#pragma once
#include "rle.hpp"
#include "threading.hpp"

namespace rw {
struct BaseColumn {
    u16 allele[5]{},weight[5]{};
    RunVotes run;
};
struct PileRead {
    u8 weight=1;
    vector<u8> seq,confidence;vector<u16> runs;vector<AnchorHit> hits;
    u8 weight_at(int q) const {return confidence.empty()?weight:confidence[q];}
};
struct Insertion { u32 position;u16 pattern;u8 length;std::array<u8,3> runs; };
struct PileTask { u32 rid,begin,end; };
struct GappedVotes {
    int sk=19;
    vector<u16> dist;
    vector<u8> trace;
    vector<char> ops;
    void base(BaseColumn& col,int b,int len,int weight) {
        if (col.allele[b]<65535) ++col.allele[b];
        col.weight[b]=std::min<int>(65535,col.weight[b]+weight);
        if (b<4) col.run.vote(len,weight);
    }
    bool align(const PileRead& read,const string& target,bool rev,int q,int m,int t,int n) {
        int limit=std::max(3,(std::max(n,m)+5)/4);
        if (std::abs(n-m)>limit) return false;
        ops.clear();
        if (!n || !m) { ops.assign(std::max(n,m),n?'D':'I');return true; }
        if (n==m) {
            int mism=0;
            for (int i=0;i<n;++i) mism+=read.seq[q+i]!=oriented_base(target,rev,t+i);
            if (mism<=1) {ops.assign(n,'M');return true;}
        }
        int band=std::min(limit,36),width=2*band+3;
        if (std::abs(n-m)>band) return false;
        size_t cells=size_t(m+1)*width;
        dist.assign(cells,65000);trace.resize(cells);
        auto cell=[&](int i,int j){return i*width+j-i+band+1;};
        dist[cell(0,0)]=0;
        for (int i=0;i<=m;++i) {
            for (int j=std::max(0,i-band);j<=std::min(n,i+band);++j) {
                if (!i && !j) continue;
                auto v=cell(i,j);int best=65000;u8 op=0;
                if (i && j) best=dist[cell(i-1,j-1)]+(read.seq[q+i-1]!=oriented_base(target,rev,t+j-1));
                if (i && dist[cell(i-1,j)]+1<best) {best=dist[cell(i-1,j)]+1;op=1;}
                if (j && dist[cell(i,j-1)]+1<best) {best=dist[cell(i,j-1)]+1;op=2;}
                dist[v]=best;trace[v]=op;
            }
        }
        if (dist[cell(m,n)]>limit) return false;
        for (int i=m,j=n;i||j;) {
            int op=trace[cell(i,j)];
            if (!op) {ops.push_back('M');--i;--j;}
            else if (op==1) {ops.push_back('I');--i;}
            else {ops.push_back('D');--j;}
        }
        std::reverse(ops.begin(),ops.end());return true;
    }
    void chain(const PileRead& read,const string& ref,u32 offset,BaseColumn* col,
               u32 begin,u32 end,vector<Insertion>& insertions) {
        auto first=read.hits[begin];bool rev=first.oriented&1;
        int tn=ref.size(),qn=read.seq.size();
        auto vote=[&](int q,int t) {
            int pos=rev?tn-1-t:t;
            base(col[pos],read.seq[q]^(rev?3:0),read.runs[q],read.weight_at(q));
        };
        int q=first.read_pos,t=first.ref_pos;
        for (int j=1;j<=80 && q>=j && t>=j && read.seq[q-j]==oriented_base(ref,rev,t-j);++j) vote(q-j,t-j);
        for (int j=0;j<sk;++j) vote(q+j,t+j);
        q+=sk;t+=sk;
        for (u32 i=begin+1;i<end;++i) {
            auto h=read.hits[i];int dq=int(h.read_pos)-q,dt=int(h.ref_pos)-t;
            if (dq<0 || dt<0) {
                if (dq!=dt || dq+sk<=0) continue;
                for (int j=0;j<sk+dq;++j) vote(q+j,t+j);
            } else {
                if ((dq || dt) && align(read,ref,rev,q,dq,t,dt)) {
                    int p=q,z=t;
                    for (size_t j=0;j<ops.size();) {
                        if (ops[j]=='M') {vote(p++,z++);++j;}
                        else if (ops[j]=='D') {base(col[rev?tn-1-z:z],4,0,read.weight_at(p));++z;++j;}
                        else {
                            size_t a=j;while (j<ops.size() && ops[j]=='I') ++j;int length=j-a;
                            if (length<=3) {
                                Insertion v{offset+u32(rev?tn-z:z),0,(u8)length,{}};
                                for (int l=0;l<length;++l) {
                                    int g=rev?length-1-l:l;
                                    v.pattern|=(read.seq[p+g]^(rev?3:0))<<(2*l);
                                    v.runs[l]=std::min<u16>(read.runs[p+g],100);
                                }
                                insertions.push_back(v);
                            }
                            p+=length;
                        }
                    }
                }
                for (int j=0;j<sk;++j) vote(h.read_pos+j,h.ref_pos+j);
            }
            q=h.read_pos+sk;t=h.ref_pos+sk;
        }
        for (int j=0;j<80 && q+j<qn && t+j<tn && read.seq[q+j]==oriented_base(ref,rev,t+j);++j) vote(q+j,t+j);
    }
};
inline void polish_sparse(vector<Unitig>& units,const Bank& raw,const Bank& compressed,const vector<u32>& ids,
                          const LocalQuality& local) {
    constexpr int sk=19,w=9;
    vector<Unitig> target(units.size());
    vector<u32> offsets(units.size()+1);
    vector<vector<u16>> prior(units.size());
    for (size_t j=0;j<units.size();++j) {
        const auto& s=units[j].seq;
        if (s.size()>=180) {
            for (char b:s) {
                auto& t=target[j].seq;
                if (t.empty() || t.back()!=b) {t+=b;prior[j].push_back(1);}
                else if (prior[j].back()<65535) ++prior[j].back();
            }
        }
        offsets[j+1]=offsets[j]+target[j].seq.size();
    }
    if (!offsets.back()) return;
    TargetIndex index(target,sk,w,sk);
    vector<BaseColumn> columns(offsets.back());
    vector<vector<Insertion>> insertions(partitions);
    int nt=omp_get_max_threads();
    vector<vector<vector<PileTask>>> work(nt,vector<vector<PileTask>>(partitions));
    for (size_t start=0;start<ids.size();) {
        size_t end=start;u64 size=0;
        do {size+=compressed.reads[end++].len;} while(end<ids.size() && size<(12<<20));
        vector<PileRead> batch(end-start);
        #pragma omp parallel
        {
            vector<u32> loc;vector<Seed> seeds;
            auto& tasks=work[omp_get_thread_num()];
            #pragma omp for schedule(static)
            for (size_t rid=start;rid<end;++rid) {
                auto& read=batch[rid-start];read.weight=read_weight(raw.reads[ids[rid]].quality);compressed.decode(rid,read.seq);
                sequence_seeds(read.seq,sk,w,loc,seeds);
                for (const auto& a:seeds) {
                    const auto* site=index.sites.find(a.key);
                    if (!site || site->oriented>=UINT32_MAX-1) continue;
                    u32 strand=site->oriented^a.rev;
                    u32 p=(strand&1)?target[strand/2].seq.size()-sk-site->pos:site->pos;
                    read.hits.push_back({a.pos,p,strand});
                }
                if (read.hits.size()<3) continue;
                std::sort(read.hits.begin(),read.hits.end(),[](auto a,auto b){
                    return a.oriented!=b.oriented?a.oriented<b.oriented:a.read_pos<b.read_pos;
                });
                auto& h=read.hits;
                for (u32 i=0;i<h.size();) {
                    u32 j=i+1;
                    while (j<h.size() && h[j].oriented==h[i].oriented) {
                        int dq=int(h[j].read_pos)-int(h[j-1].read_pos),dt=int(h[j].ref_pos)-int(h[j-1].ref_pos);
                        if (dt<=0 || std::max(dq,dt)>490 || std::abs(dt-dq)>std::max(6,std::max(dq,dt)/6)) break;
                        ++j;
                    }
                    if (j-i>=3 && h[j-1].read_pos-h[i].read_pos>=18) {
                        u32 id=h[i].oriented/2;
                        tasks[id%partitions].push_back({u32(rid-start),i,j});
                        if (read.runs.empty()) {
                            compress_runs(raw,ids[rid],read.seq,&read.runs);
                            run_weights(local,ids[rid],read.runs,read.confidence);
                        }
                    }
                    i=j;
                }
            }
        }
        #pragma omp parallel for schedule(dynamic,1)
        for (int s=0;s<partitions;++s) {
            GappedVotes scan;scan.sk=sk;
            for (auto& local:work) {
                for (auto task:local[s]) {
                    auto& read=batch[task.rid];u32 id=read.hits[task.begin].oriented/2;
                    scan.chain(read,target[id].seq,offsets[id],columns.data()+offsets[id],task.begin,task.end,insertions[s]);
                }
                local[s].clear();
            }
        }
        start=end;
    }
    std::unordered_map<u32,string> additions;
    for (auto& list:insertions) {
        std::sort(list.begin(),list.end(),[](auto a,auto b){
            if (a.position!=b.position) return a.position<b.position;
            return a.length!=b.length?a.length<b.length:a.pattern<b.pattern;
        });
        for (size_t i=0;i<list.size();) {
            size_t j=i+1;auto v=list[i];
            while (j<list.size() && list[j].position==v.position && list[j].length==v.length && list[j].pattern==v.pattern) ++j;
            if (v.position<columns.size() && j-i>=2) {
                auto& col=columns[v.position];int depth=std::accumulate(col.allele,col.allele+5,0);
                int id=std::upper_bound(offsets.begin(),offsets.end(),v.position)-offsets.begin()-1;
                bool high=units[id].depth>12;
                if (j-i>=size_t(high?3:2) && (j-i)*100>=size_t((high?70:55)*depth)) {
                    string add;
                    for (int l=0;l<v.length;++l) {
                        RunVotes vote;for (size_t z=i;z<j;++z) vote.vote(list[z].runs[l]);
                        add.append(vote.length(),letters[(v.pattern>>(2*l))&3]);
                    }
                    additions[v.position]=std::move(add);
                }
            }
            i=j;
        }
    }
    size_t edits=0;
    for (size_t t=0;t<units.size();++t) {
        const auto& s=target[t].seq;if(s.empty())continue;
        string out;out.reserve(units[t].seq.size());
        for (u32 i=0;i<s.size();++i) {
            u32 pos=offsets[t]+i;auto& col=columns[pos];
            if (!additions.empty()) {
                auto it=additions.find(pos);if (it!=additions.end()) {out+=it->second;++edits;}
            }
            int original=base_code[(u8)s[i]],best=original,weight=0,depth=0;
            bool high=units[t].depth>12;
            for(int j=0;j<5;++j) {
                depth+=col.allele[j];weight+=col.weight[j];
                if(col.weight[j]>col.weight[best])best=j;
            }
            if(col.allele[best]<(high?3:2) || col.weight[best]*100<(high?70:55)*weight)best=original;
            if (best!=original) ++edits;
            if (best==4) continue;
            int run=prior[t][i];
            if (depth-col.allele[4]>=(high?4:2)) {
                if (units[t].depth>1) col.run.vote(run,high?5:2);
                run=col.run.length();
            }
            out.append(run,letters[best]);
        }
        units[t].seq=std::move(out);
    }
    report("Polished "+std::to_string(offsets.back())+" run positions, "+std::to_string(edits)+" base edits");
}
} // namespace rw
