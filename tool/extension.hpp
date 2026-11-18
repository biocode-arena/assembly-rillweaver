#pragma once
#include "links.hpp"
#include "spectrum.hpp"

namespace rw {
struct EndWord {u32 port=UINT32_MAX;bool rev=false;};
struct ExtensionRead {u32 port,rid;int start,step,length,overlap;};
inline void grow_short_ends(vector<Unitig>& u,const Bank& reads,const Spectrum& spectrum) {
    constexpr int k=25,max_grow=135;
    constexpr u64 mask=(u64(1)<<(2*k))-1;
    Table<EndWord> endpoints;Table<u8> represented;
    vector<u8> seq;vector<u32> loc;vector<Seed> seeds;
    for(u32 port=0;port<u.size()*2;++port) {
        auto& e=u[port/2];int n=e.seq.size();
        if(n<155 || n>4500 || e.depth>11 || (e.blocked_ends&(1<<(port&1))))continue;
        u64 f=0,r=0;
        for(int j=k-1;j>=0;--j){u64 b=end_base(u,port,j);f=(f<<2)|b;r=(r>>2)|((b^3)<<(2*k-2));}
        auto& site=endpoints.get(mix(std::min(f,r)+1));
        if(site.port==UINT32_MAX)site={port,r<f};else site.port=UINT32_MAX-1;
    }
    if(!endpoints.size())return;
    for(u32 id=0;id<u.size();++id) {
        auto& s=u[id].seq;seq.resize(s.size());u64 f=0,r=0;
        for(int j=0;j<int(s.size());++j) {
            u64 b=base_code[(u8)s[j]];seq[j]=b;f=((f<<2)|b)&mask;r=(r>>2)|((b^3)<<(2*k-2));
            if(j<k-1)continue;
            auto* site=endpoints.find_mut(mix(std::min(f,r)+1));
            if(site && site->port<UINT32_MAX-1) {
                u32 p=site->port;
                if(p/2!=id || ((p&1)?j+1!=int(s.size()):j+1!=k))site->port=UINT32_MAX-1;
            }
        }
        if(s.size()>=240) {
            sequence_seeds(seq,21,9,loc,seeds);
            for(auto a:seeds)represented.get(a.key)=1;
        }
    }
    vector<vector<ExtensionRead>> bag(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,64)
    for(u32 rid=0;rid<reads.size();++rid) {
        auto& meta=reads.reads[rid];if(meta.len<34 || meta.quality>14)continue;
        auto* raw=reads.data(rid);u64 f=0,r=0;
        for(int j=0;j<int(meta.len);++j) {
            u64 b=Bank::get(raw,j);f=((f<<2)|b)&mask;r=(r>>2)|((b^3)<<(2*k-2));
            if(j<k-1)continue;
            const auto* site=endpoints.find(mix(std::min(f,r)+1));if(!site || site->port>=UINT32_MAX-1)continue;
            bool rev=(r<f)!=site->rev;int end=rev?j-k:j+1,step=rev?-1:1;
            int length=rev?end+1:int(meta.len)-end;if(length<=0)continue;
            int compare=std::min<int>({160,int(u[site->port/2].seq.size()),int(meta.len)-length});
            int i=k;
            while(i<compare && (Bank::get(raw,end-step*(i+1))^(rev?3:0))==end_base(u,site->port,i))++i;
            if(i>=34 && (i==compare || i>=65))
                bag[omp_get_thread_num()].push_back({site->port,rid,end,step,std::min(max_grow,length),i});
        }
    }
    vector<vector<ExtensionRead>> by_end(2*u.size());
    for(const auto& part:bag)for(auto h:part)by_end[h.port].push_back(h);
    vector<string> extensions(2*u.size());size_t added=0;
    #pragma omp parallel reduction(+:added)
    {
        vector<u8> b;vector<u32> positions;vector<Seed> marks;
        #pragma omp for schedule(dynamic,64)
        for(u32 port=0;port<u.size()*2;++port) {
            auto& vv=by_end[port];if(vv.empty())continue;
            auto& ext=extensions[port];u64 f=0,r=0;constexpr u64 mask21=(u64(1)<<42)-1;
            for(int i=19;i>=0;--i){u64 x=end_base(u,port,i);f=(f<<2)|x;r=(r>>2)|((x^3)<<40);}
            int trusted=0;
            for(int j=0;j<max_grow && !vv.empty();++j) {
                int votes[4]{},match[4]{};
                for(auto h:vv) {
                    int x=Bank::get(reads.data(h.rid),h.start+h.step*j)^(h.step<0?3:0);
                    ++votes[x];match[x]=std::max(match[x],h.overlap);
                }
                int best=std::max_element(votes,votes+4)-votes,alt=0;
                for(int x=0;x<4;++x)if(x!=best)alt=std::max(alt,votes[x]);
                if(votes[best]<=4*alt || (votes[best]==1 && match[best]<46))break;
                f=((f<<2)|best)&mask21;r=(r>>2)|(u64(best^3)<<40);
                int depth=spectrum(f,r);
                if(!depth && votes[best]<2)break;
                if(votes[best]>=2 || depth>=2)trusted=j+1;
                ext.push_back(letters[best]);size_t dst=0;
                for(auto h:vv)if(h.length>j+1 && (Bank::get(reads.data(h.rid),h.start+h.step*j)^(h.step<0?3:0))==best)vv[dst++]=h;
                vv.resize(dst);
            }
            if(ext.size()>size_t(trusted+8))ext.resize(trusted+8);
            b.resize(ext.size());for(size_t j=0;j<ext.size();++j)b[j]=base_code[(u8)ext[j]];
            sequence_seeds(b,21,9,positions,marks);
            int first=-1,last=-1;
            for(auto m:marks)if(represented.find(m.key)) {
                if(first<0 || int(m.pos)-last>26)first=m.pos;
                else if(int(m.pos)-first>=6) {ext.resize(first+21);break;}
                last=m.pos;
            }
            added+=ext.size();
        }
    }
    for(u32 id=0;id<u.size();++id) {
        auto& left=extensions[2*id];auto& right=extensions[2*id+1];
        if(!left.empty() || !right.empty())u[id].seq=reverse_complement(left)+u[id].seq+right;
    }
    report("Extended low-depth contig ends by "+std::to_string(added)+" bases");
}
}
