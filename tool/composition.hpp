#pragma once
#include "graph.hpp"

namespace rw {
// A mixture of strand-invariant tetranucleotide profiles learned from the current
// assembly supplies a second observation at poorly spanned molecule junctions.
inline const std::array<u8,256> tetra_class=[] {
    std::array<u8,256> ids{};u8 next=0;
    for(int w=0;w<256;++w) {
        int r=0,a=w;
        for(int j=0;j<4;++j){r=(r<<2)|((a^3)&3);a>>=2;}
        if(r<w)ids[w]=ids[r];else ids[w]=next++;
    }
    return ids;
}();
struct Composition {
    static constexpr int groups=12,classes=136,tile=24;
    using Scores=std::array<double,groups>;
    std::array<Scores,classes> log_odds{};
    int k=0;
    Composition(const vector<Unitig>& units) {
        struct Window {std::array<u16,classes> count{};int gc=0,id=0;};
        vector<Window> windows;size_t bases=0;
        for(const auto& e:units)bases+=e.seq.size();
        size_t stride=std::max<size_t>(560,bases/22000);
        for(const auto& e:units) {
            const auto& s=e.seq;if(s.size()<450)continue;
            for(size_t offset=0;offset+450<=s.size();offset+=stride) {
                int length=std::min<size_t>(650,s.size()-offset);
                Window v;u8 word=0;
                for(int j=0;j<length;++j) {
                    u8 x=base_code[(u8)s[offset+j]];word=(word<<2)|x;
                    v.gc+=x==1 || x==2;
                    if(j>=3)++v.count[tetra_class[word]];
                }
                v.gc=10000*v.gc/length;windows.emplace_back(std::move(v));
                if(windows.size()>=46000)break;
            }
            if(windows.size()>=46000)break;
        }
        if(windows.size()<160)return;
        k=std::clamp<int>(std::sqrt(windows.size()/25),3,groups);
        std::sort(windows.begin(),windows.end(),[](const auto& a,const auto& b){return a.gc<b.gc;});
        for(size_t i=0;i<windows.size();++i)windows[i].id=i*k/windows.size();
        for(int round=0;round<7;++round) {
            std::array<std::array<int,classes>,groups> counts{};std::array<int,groups> sum{};
            std::array<int,classes> background{};int total=0;
            for(const auto& v:windows) {
                for(int j=0;j<classes;++j)counts[v.id][j]+=v.count[j];
            }
            for(int g=0;g<k;++g)for(int j=0;j<classes;++j) {
                sum[g]+=counts[g][j];background[j]+=counts[g][j];
            }
            for(int j=0;j<classes;++j)total+=background[j];
            for(int g=0;g<k;++g)for(int j=0;j<classes;++j) {
                double bg=(background[j]+1.)/(total+classes);
                log_odds[j][g]=.25*std::log((counts[g][j]+500*bg)/((sum[g]+500.)*bg));
            }
            if(round==6)break;
            int changed=0;
            #pragma omp parallel for reduction(+:changed) schedule(static)
            for(size_t z=0;z<windows.size();++z) {
                auto& v=windows[z];Scores fit{};
                for(int j=0;j<classes;++j)if(v.count[j])
                    for(int g=0;g<k;++g)fit[g]+=v.count[j]*log_odds[j][g];
                int id=std::max_element(fit.begin(),fit.begin()+k)-fit.begin();
                changed+=id!=v.id;v.id=id;
            }
            if(!changed)break;
        }
    }
    vector<Scores> prefix(const string& s) const {
        vector<Scores> bins(s.size()/tile+2);Scores total{};u8 word=0;
        for(int j=0;j<int(s.size());++j) {
            word=(word<<2)|base_code[(u8)s[j]];
            if(j>=3) {
                const auto& odds=log_odds[tetra_class[word]];
                for(int g=0;g<k;++g)total[g]+=odds[g];
            }
            if((j+1)%tile==0)bins[(j+1)/tile]=total;
        }
        bins.back()=total;return bins;
    }
    double disagreement(const vector<Scores>& bins,int n,int a,int b) const {
        int l0=std::max(0,a-350)/tile,l1=std::max(0,a-8)/tile;
        int r0=std::min(n,b+8)/tile,r1=std::min(n,b+350)/tile;
        if(std::min(l1-l0,r1-r0)<5)return 0;
        double left=-1e20,right=left,joint=left;
        for(int g=0;g<k;++g) {
            double l=bins[l1][g]-bins[l0][g],r=bins[r1][g]-bins[r0][g];
            left=std::max(left,l);right=std::max(right,r);joint=std::max(joint,l+r);
        }
        return left+right-joint;
    }
};
}
