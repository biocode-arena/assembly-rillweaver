#pragma once
#include "common.hpp"

namespace rw {
struct ReadEdge {u32 to=UINT32_MAX;u16 overlap=0;};
struct ReadPrefix {u32 first=UINT32_MAX;u16 count=0;};
inline vector<string> low_depth_paths(const Bank& bank,int minimum) {
    constexpr int seed=17;
    vector<u32> ids;
    for(u32 i=0;i<bank.size();++i)if(bank.reads[i].quality<=11 && bank.reads[i].len>=u32(minimum))ids.push_back(i);
    if(ids.empty())return {};
    u32 n=ids.size();Table<ReadPrefix> index;vector<u32> next(2*n,UINT32_MAX);
    auto value=[&](u32 strand,u32 pos) {
        u32 rid=ids[strand/2];const u8* packed=bank.data(rid);
        return (strand&1)?u8(Bank::get(packed,bank.reads[rid].len-pos-1)^3):Bank::get(packed,pos);
    };
    auto key=[](u64 word){u64 h=mix(word+1);return h?h:1;};
    for(u32 a=0;a<2*n;++a){
        u64 word=0;for(int j=0;j<seed;++j)word=(word<<2)|value(a,j);
        auto& e=index.get(key(word));next[a]=e.first;e.first=a;if(e.count<65535)++e.count;
    }
    vector<vector<ReadEdge>> outgoing(2*n);vector<u8> contained(n);
    #pragma omp parallel
    {
        vector<u8> seq;
        #pragma omp for schedule(dynamic,32)
        for(u32 a=0;a<2*n;++a){
            int len=bank.reads[ids[a/2]].len;seq.resize(len);
            for(int i=0;i<len;++i)seq[i]=value(a,i);
            u64 word=0,mask=(u64(1)<<(2*seed))-1;
            for(int i=0;i<seed-1;++i)word=(word<<2)|seq[i];
            for(int p=0;p<=len-minimum;++p){
                word=((word<<2)|seq[p+seed-1])&mask;
                const auto* e=index.find(key(word)); if(!e || e->count>100)continue;
                int avail=len-p;
                for(u32 b=e->first;b!=UINT32_MAX;b=next[b]){
                    if(b/2==a/2)continue;
                    int blen=bank.reads[ids[b/2]].len,compare=std::min(avail,blen),j=seed;
                    const u8* packed=bank.data(ids[b/2]);
                    if(b&1) {while(j<compare && seq[p+j]==(Bank::get(packed,blen-1-j)^3))++j;}
                    else {while(j<compare && seq[p+j]==Bank::get(packed,j))++j;}
                    if(j<compare)continue;
                    if(blen<=avail){
                        if(blen<len || b/2>a/2)__atomic_store_n(&contained[b/2],1,__ATOMIC_RELAXED);
                    } else if(!p) __atomic_store_n(&contained[a/2],1,__ATOMIC_RELAXED);
                    else outgoing[a].push_back({b,(u16)avail});
                }
            }
        }
    }
    vector<ReadEdge> choice(2*n);
    #pragma omp parallel for schedule(dynamic,128)
    for(u32 a=0;a<2*n;++a)if(!contained[a/2]){
        auto& v=outgoing[a];
        std::sort(v.begin(),v.end(),[](auto x,auto y){return x.overlap!=y.overlap?x.overlap>y.overlap:x.to<y.to;});
        vector<ReadEdge> kept;
        for(auto x:v)if(!contained[x.to/2]){
            bool redundant=false;
            for(auto y:kept){
                int ext=std::min(bank.reads[ids[x.to/2]].len-x.overlap,bank.reads[ids[y.to/2]].len-y.overlap);
                int j=0;while(j<ext && value(x.to,j+x.overlap)==value(y.to,j+y.overlap))++j;
                if(j==ext){redundant=true;break;}
            }
            if(!redundant)kept.push_back(x);
            if(kept.size()>1)break;
        }
        if(kept.size()==1)choice[a]=kept.front();
    }
    vector<vector<ReadEdge>>().swap(outgoing);
    vector<ReadEdge> step(2*n);
    for(u32 a=0;a<2*n;++a) {
        auto b=choice[a];
        if(b.to!=UINT32_MAX && choice[b.to^1].to==(a^1)) step[a]=b;
    }
    vector<string> result;vector<u8> used(n);
    auto walk=[&](u32 a){
        if(step[a].to==UINT32_MAX)return;
        string s;int skip=0,count=0;
        do{
            used[a/2]=1;++count;int len=bank.reads[ids[a/2]].len;
            for(int j=skip;j<len;++j)s.push_back(letters[value(a,j)]);
            auto edge=step[a];a=edge.to;skip=edge.overlap;
        }while(a!=UINT32_MAX && !used[a/2]);
        if(count>=2)result.emplace_back(std::move(s));
    };
    for(u32 a=0;a<2*n;++a)if(!used[a/2] && step[a^1].to==UINT32_MAX)walk(a);
    for(u32 a=0;a<2*n;++a)if(!used[a/2])walk(a);
    report("Joined low-depth fragments into "+std::to_string(result.size())+" reciprocal overlap paths");
    return result;
}
} // namespace rw
