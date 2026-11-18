#pragma once
#include "common.hpp"

namespace rw {
class Spectrum {
    // A reversible permutation of a 42-bit word gives a partition and a 28-bit key.
    // Four remaining bits in each slot hold a saturating frequency.
    static constexpr u64 full=(u64(1)<<42)-1;
    static constexpr u32 suffix=(1u<<28)-1;
    struct Bin {
        vector<u32> slots; u32 used=0;
        u32& slot(u32 x) {
            size_t mask=slots.size()-1,i=x&mask;
            while (slots[i] && (slots[i]&suffix)!=x) i=(i+1)&mask;
            return slots[i];
        }
        void add(u32 key) {
            if (used*10>=slots.size()*8) {
                auto old=std::move(slots);
                slots.assign(old.empty()?32:old.size()*2,0);
                for (u32 x:old) if (x) slot(x&suffix)=x;
            }
            u32& x=slot(key);
            if (!x) { ++used; x=key|(1<<28); }
            else if ((x>>28)<15) x+=1<<28;
        }
        int get(u32 key) const {
            if (slots.empty()) return 0;
            size_t mask=slots.size()-1,i=key&mask;
            while (slots[i] && (slots[i]&suffix)!=key) i=(i+1)&mask;
            return slots[i]>>28;
        }
    };
    vector<Bin> bins;
    static u64 permute(u64 x) {
        x^=x>>21; x=(x*0x9e3779b185ebca87ULL)&full;
        x^=x>>19; x=(x*0xc2b2ae3d27d4eb4fULL)&full; return x^(x>>21);
    }
public:
    static constexpr int k=21;
    Spectrum(const Bank& bank):bins(1<<14) {
        vector<vector<vector<u64>>> buffers(omp_get_max_threads(),vector<vector<u64>>(256));
        for (size_t start=0;start<bank.size();) {
            size_t end=start; u64 len=0;
            do { len+=bank.reads[end++].len; } while (end<bank.size() && len<(12<<20));
            #pragma omp parallel
            {
                auto& local=buffers[omp_get_thread_num()];
                #pragma omp for schedule(static)
                for (size_t rid=start;rid<end;++rid) {
                    u64 f=0,r=0; const auto* seq=bank.data(rid);
                    for (u32 j=0;j<bank.reads[rid].len;++j) {
                        u8 b=Bank::get(seq,j); f=((f<<2)|b)&full; r=(r>>2)|(u64(b^3)<<40);
                        if (j+1>=k) {
                            u64 h=permute(std::min(f,r)); local[h>>34].push_back(h);
                        }
                    }
                }
            }
            #pragma omp parallel for schedule(dynamic,1)
            for (int i=0;i<256;++i) {
                for (auto& buf:buffers) {
                    for (u64 h:buf[i]) bins[h>>28].add(h&suffix);
                    buf[i].clear();
                }
            }
            start=end;
        }
    }
    int operator()(u64 f,u64 r) const {
        u64 h=permute(std::min(f,r)); return bins[h>>28].get(h&suffix);
    }
};
struct Fragment { string seq; float depth; };
struct Correction {
    static constexpr int k=Spectrum::k;
    vector<u8> seq,c;
    vector<u64> f,r;
    std::array<u32,16> hist{};
    int median=0,fixed=0,cuts=0;
    void lookup(const Spectrum& dict) {
        int n=seq.size(),m=n-k+1; f.resize(m); r.resize(m); c.resize(m); hist.fill(0);
        u64 a=0,b=0,mask=(u64(1)<<(k*2))-1;
        for (int i=0;i<n;++i) {
            a=((a<<2)|seq[i])&mask; b=(b>>2)|(u64(seq[i]^3)<<(2*k-2));
            if (i<k-1) continue;
            int pos=i-k+1; f[pos]=a;r[pos]=b;c[pos]=dict(a,b);++hist[c[pos]];
        }
        int sum=0;median=0;
        while (median<15 && (sum+=hist[median])*2<m) ++median;
    }
    int alternative(const Spectrum& dict,int s,int p,int x) const {
        u64 change=seq[p]^x;
        return dict(f[s]^(change<<(2*(s+k-1-p))),r[s]^(change<<(2*(p-s))));
    }
    int competing_path(const Spectrum& dict,int s,bool reverse) const {
        constexpr u64 mask=(u64(1)<<42)-1;
        u64 a=reverse?r[s]:f[s],b=reverse?f[s]:r[s];
        int last=a&3,best=0;
        for(int alt=0;alt<4;++alt)if(alt!=last) {
            u64 change=alt^last,word=a^change,rc=b^(change<<40);
            int count=dict(word,rc);if(count<=0)continue;
            best=std::max(best,count);
            for(int step=0;step<12 && best<3;++step) {
                int next=-1,max_count=0;
                for(int x=0;x<4;++x) {
                    int support=dict(((word<<2)|x)&mask,(rc>>2)|(u64(x^3)<<40));
                    if(support>max_count){next=x;max_count=support;}
                }
                if(next<0)break;
                best=std::max(best,max_count);
                word=((word<<2)|next)&mask;rc=(rc>>2)|(u64(next^3)<<40);
            }
        }
        return best;
    }
    bool repair(const Spectrum& dict,const u8* qual,int lo,int hi,int l,int rpos) {
        int n=seq.size(),best_gain=0,best_pos=-1,best_base=0;
        for (int p=lo;p<hi;++p) {
            if (p-lo>2 && hi-p>3 && hi-lo>12) continue;
            int left=std::max({0,p-k+1,l}),right=std::min({p,n-k,rpos-1});
            if (left>right) continue;
            int steps=std::min(7,right-left+1),original=0,scores[4]{},seen[4]{},solid[4]{};
            for (int z=0;z<steps;++z) {
                int s=steps==1?left:left+z*(right-left)/(steps-1);
                original+=std::min<int>(8,c[s]);
                for (int x=0;x<4;++x) if (x!=seq[p]) {
                    int count=alternative(dict,s,p,x);
                    scores[x]+=std::min(count,8); seen[x]+=(count>0);solid[x]+=(count>1);
                }
            }
            int q=qual?Bank::get(qual,p):3;
            for (int x=0;x<4;++x) if (x!=seq[p]) {
                if (seen[x]*3<steps*2) continue;
                bool supported=solid[x]>=std::min(3,steps) && scores[x]>=original+std::max(2,steps/2);
                bool poor_base=q<=1 && seen[x]==steps && scores[x]>=original && steps>=3;
                if (!supported && !poor_base) continue;
                int other=0;
                for (int y=0;y<4;++y) if (y!=x) other=std::max(other,scores[y]);
                if (scores[x]-other<2) continue;
                int gain=(scores[x]-original)*4+seen[x]+(3-q)*2;
                if (gain>best_gain) { best_gain=gain; best_base=x;best_pos=p; }
            }
        }
        if (best_pos<0) return false;
        seq[best_pos]=best_base; ++fixed; return true;
    }
    void run(const Spectrum& dict,const Bank& bank,u32 id,vector<Fragment>& out) {
        bank.decode(id,seq); int n=seq.size(),m=n-k+1; if (m<=0) return;
        const u8* qual=bank.quality_data(id); lookup(dict);
        for (int round=0;round<2;++round) {
            bool change=false; int weak=median>=13?2:1;
            for (int l=0;l<m;) {
                if (c[l]>weak) { ++l; continue; }
                int j=l+1;while (j<m && c[j]<=weak) ++j;
                if (l || j<m) {
                    int lo=l?l+k-1:0,hi=j==m?n:j;
                    if (hi>lo && repair(dict,qual,lo,hi,l,j)) change=true;
                }
                l=j;
            }
            if (!change) break;
            lookup(dict);
        }
        int keep=0;
        auto emit=[&](int stop) {
            if (stop-keep<25) return;
            Fragment v;v.seq.resize(stop-keep);
            for (int i=keep;i<stop;++i) v.seq[i-keep]=letters[seq[i]];
            v.depth=median;out.emplace_back(std::move(v));
        };
        int weak=median>=13?2:1;
        for (int l=0;l<m;) {
            if (c[l]>weak) { ++l; continue; }
            int j=l+1;while (j<m && c[j]<=weak) ++j;
            bool left=l>0,right=j<m;
            bool internal=left && right && j-l>=k-7;
            if (internal || (left!=right)) {
                int alt_l=left?competing_path(dict,l,false):0;
                int alt_r=right?competing_path(dict,j-1,true):0;
                bool localized=(j-l>=k-5 && j-l<=k+4);
                if (internal && ((localized && alt_l && alt_r) || std::max(alt_l,alt_r)>=2)) {
                    emit(l+k-1); keep=j; ++cuts;
                } else if (!left && right && (alt_r>=2 || (alt_r && j<k && qual && Bank::get(qual,j-1)<=1))) {
                    keep=j;
                } else if (left && !right && (alt_l>=2 || (alt_l && m-l<k && qual && Bank::get(qual,l+k-1)<=1))) {
                    emit(l+k-1); keep=n;
                }
            }
            l=j;
        }
        emit(n);
    }
};
inline Bank correct_short(const Bank& raw,const Spectrum& dict) {
    Bank clean; u64 fixed=0,cuts=0;
    for (size_t start=0;start<raw.size();) {
        size_t end=std::min(raw.size(),start+32768);
        vector<vector<Fragment>> batch(end-start);
        #pragma omp parallel reduction(+:fixed,cuts)
        {
            Correction scan;
            #pragma omp for schedule(dynamic,32)
            for (size_t t=start;t<end;++t) scan.run(dict,raw,t,batch[t-start]);
            fixed+=scan.fixed; cuts+=scan.cuts;
        }
        for (auto& fragments:batch) for (auto& f:fragments) clean.add(f.seq,f.depth);
        start=end;
    }
    report("Corrected "+std::to_string(fixed)+" base calls and split "+std::to_string(cuts)+" weak junctions");
    return clean;
}
} // namespace rw
