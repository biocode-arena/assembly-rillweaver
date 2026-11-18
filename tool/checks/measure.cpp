// Development-only reference comparison; unique exact seeds, collinear chains and intervening edits.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using u64=uint64_t; using u32=uint32_t;
constexpr int k=21;
const string bases="ACGT";
array<int,256> code;
u64 mix64(u64 v){v^=v>>30;v*=0xbf58476d1ce4e5b9ULL;v^=v>>27;v*=0x94d049bb133111ebULL;return v^(v>>31);}
struct Record {string name,seq;};
vector<Record> fasta(const string& path){
    ifstream f(path); if (!f)throw runtime_error("Cannot open "+path);
    string line;vector<Record> v;
    while(getline(f,line)){
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        if(line.empty())continue;
        if(line[0]=='>')v.push_back({line.substr(1,line.find(' ')-1),{}});
        else v.back().seq+=line;
    }
    return v;
}
template<class Fn> void seeds(const string& s,Fn emit){
    u64 a=0,b=0,mask=(u64(1)<<(k*2))-1;int run=0;
    for(int p=0;p<(int)s.size();p++){
        int x=code[(unsigned char)s[p]];
        if(x<0){a=b=0;run=0;continue;}
        a=((a<<2)|x)&mask; b=(b>>2)|(u64(x^3)<<(2*k-2));++run;
        if(run>=k && !(mix64(min(a,b))&7))emit(min(a,b),p+1-k,b<a);
    }
}
struct RefPos{int ref,pos;bool rev;};
struct Hit{int q,t,id;};  // target positions in the oriented reference
struct Chain{int qs,qe,rs,re,id,err,count;};
int edits(const char* a,int m,const char* b,int n){
    if(m==n && equal(a,a+m,b))return 0;
    if(!m||!n)return max(n,m);
    vector<int> x(n+1),y(n+1);iota(x.begin(),x.end(),0);
    for(int i=1;i<=m;++i){
        y[0]=i;
        for(int j=1;j<=n;++j)y[j]=min({x[j]+1,y[j-1]+1,x[j-1]+(a[i-1]!=b[j-1])});
        x.swap(y);
    }
    return x[n];
}
bool compatible(const string& q,int qs,int qe,const string& t,int predicted) {
    constexpr int band=30;
    array<int,2*band+3> old,next;
    old.fill(0);old.front()=old.back()=10000;
    for(int i=1;i<=qe-qs;++i){
        next.fill(10000);
        for(int d=-band;d<=band;++d){
            int j=predicted+i+d,z=d+band+1;
            if(j<=0||j>(int)t.size())continue;
            next[z]=min({old[z]+(q[qs+i-1]!=t[j-1]),old[z+1]+1,next[z-1]+1});
        }
        old.swap(next);
    }
    return *min_element(old.begin(),old.end())<=max(3,int(.03*(qe-qs)));
}
int main(int argc,char**argv){
    if(argc<3){cerr<<"measure <assembly.fa> <reference.fa> ...\n";return 2;}
    code.fill(-1);for(int i=0;i<4;++i)code[bases[i]]=i;
    vector<Record> refs;vector<int> group;vector<string> names;
    for(int i=2;i<argc;i++){
        names.push_back(filesystem::path(argv[i]).stem().string());
        for(auto& r:fasta(argv[i])){refs.emplace_back(std::move(r));group.push_back(i-2);}
    }
    vector<string> orient(refs.size()*2);vector<vector<unsigned char>> covered;
    unordered_map<u64,RefPos> index;u64 genome=0;
    for(auto& r:refs)genome+=r.seq.size();
    index.reserve(genome/7);
    for(int i=0;i<(int)refs.size();i++){
        auto& s=refs[i].seq;orient[2*i]=s;orient[2*i+1].resize(s.size(),'N');
        for(int j=0;j<(int)s.size();j++){int c=code[(unsigned char)s[j]];if(c>=0)orient[2*i+1][s.size()-1-j]=bases[c^3];}
        covered.emplace_back(s.size(),0);
        seeds(s,[&](u64 key,int p,bool r){
            auto v=index.emplace(key,RefPos{i,p,r});if(!v.second)v.first->second.ref=-1;
        });
    }
    u64 total=0,aligned=0,mapped=0,errs=0,switches=0,hard=0;int ncontig=0,maxaln=0;vector<int> lengths;
    auto cs=fasta(argv[1]);
    for(auto& rec:cs){
        auto& s=rec.seq;int n=s.size();if(n<500)continue;
        total+=n;++ncontig;
        vector<Hit> h;
        seeds(s,[&](u64 key,int q,bool r){auto it=index.find(key);if(it==index.end()||it->second.ref<0)return;
            auto v=it->second;bool rev=r^v.rev;int pos=rev?int(refs[v.ref].seq.size())-k-v.pos:v.pos;
            h.push_back({q,pos,v.ref*2+rev});
        });
        // First group consecutive collinear hits; then combine well-supported fragments across outliers.
        vector<pair<int,int>> groups;
        for(int i=0;i<(int)h.size();){
            int j=i+1;
            while(j<(int)h.size() && h[j].id==h[i].id){
                int dq=h[j].q-h[j-1].q,dt=h[j].t-h[j-1].t;
                if(dt<=0||abs(dt-dq)>max(30,int(.12*dq)) || max(dq,dt)>4500)break;
                ++j;
            }
            if(j-i>=3)groups.emplace_back(i,j);
            i=j;
        }
        vector<vector<int>> chains;
        for(auto ij:groups){
            int i=ij.first,j=ij.second; bool merge=false;
            if(!chains.empty()){
                auto v=h[chains.back().back()];
                int dq=h[i].q-v.q,dt=h[i].t-v.t;
                merge=v.id==h[i].id&&dt>0&&abs(dt-dq)<=max(40,int(.15*dq))&&max(dq,dt)<4500;
            }
            if(!merge)chains.emplace_back();
            for(int l=i;l<j;++l)chains.back().push_back(l);
        }
        vector<Chain> valid;
        for(auto& ch:chains){
            Hit first=h[ch.front()],last=h[ch.back()];
            if(last.q-first.q+k<80)continue;
            Chain c{first.q,last.q+k,first.t,last.t+k,first.id,0,(int)ch.size()};
            auto& t=orient[c.id];int lastq=first.q+k,lastr=first.t+k;
            for(size_t z=1;z<ch.size();z++){
                Hit v=h[ch[z]];
                if(v.q>=lastq&&v.t>=lastr)
                    c.err+=edits(s.data()+lastq,v.q-lastq,t.data()+lastr,v.t-lastr);
                else if(v.q-lastq!=v.t-lastr) c.err+=abs((v.q-lastq)-(v.t-lastr));
                lastq=v.q+k;lastr=v.t+k;
            }
            while(c.qs>0&&c.rs>0&&s[c.qs-1]==t[c.rs-1]){--c.qs;--c.rs;}
            while(c.qe<n&&c.re<(int)t.size()&&s[c.qe]==t[c.re]){++c.qe;++c.re;}
            for(int side=0;side<2;side++){
                int m=side?n-c.qe:c.qs;
                if(m>0&&m<70&&(side?c.re+m<=(int)t.size():c.rs>=m)){
                    int e=edits(s.data()+(side?c.qe:0),m,t.data()+(side?c.re:c.rs-m),m);
                    if(e<=max(3,m/6)){
                        if(side){c.qe+=m;c.re+=m;}else{c.qs-=m;c.rs-=m;}c.err+=e;
                    }
                }
            }
            valid.push_back(c);
        }
        int prev=-1,query_end=0;
        for(int i=0;i<(int)valid.size();i++){
            auto c=valid[i];int rid=c.id/2;int rs=c.rs,re=c.re;
            if(c.id&1){rs=refs[rid].seq.size()-c.re;re=refs[rid].seq.size()-c.rs;}
            int trim=max(0,query_end-c.qs);
            if(c.qe-c.qs<=trim || re-rs<=trim)continue;
            if(c.id&1)re-=trim;else rs+=trim;
            query_end=c.qe;
            fill(covered[rid].begin()+rs,covered[rid].begin()+re,1);aligned+=re-rs;
            mapped+=c.qe-c.qs-trim;errs+=c.err;
            maxaln=max(maxaln,int(c.qe-c.qs-trim));lengths.push_back(c.qe-c.qs-trim);
            if(c.qe-c.qs>=250){
                if(prev>=0){auto p=valid[prev];
                    if(p.id!=c.id || abs((c.rs-p.re)-(c.qs-p.qe))>1000) { ++switches;
                    int q0=max(p.qs,p.qe-1000),q1=min(c.qe,c.qs+1000);
                    bool soft=compatible(s,c.qs,q1,orient[p.id],p.re+c.qs-p.qe) ||
                              compatible(s,q0,p.qe,orient[c.id],c.rs+q0-c.qs);
                    hard+=!soft;
                    if(getenv("SHOW_SWITCHES"))cerr<<rec.name<<" "<<p.id<<":"<<p.rs<<"-"<<p.re<<" q"<<p.qs<<"-"<<p.qe<<" "<<c.id<<":"<<c.rs<<"-"<<c.re<<" q"<<c.qs<<"-"<<c.qe<<" "<<s.substr(max(0,p.qe-15),min(n,p.qe+40)-max(0,p.qe-15))<<(soft?" compatible":" incompatible")<<"\n"; }
                }
                prev=i;
            }
        }
    }
    vector<u64> all(names.size()),cov(names.size());
    for(int i=0;i<(int)refs.size();++i){all[group[i]]+=refs[i].seq.size();cov[group[i]]+=count(covered[i].begin(),covered[i].end(),1);}
    u64 recovered=accumulate(cov.begin(),cov.end(),u64(0));sort(lengths.rbegin(),lengths.rend());
    u64 cum=0;int nga50=0;for(int l:lengths){cum+=l;if(cum*2>=genome){nga50=l;break;}}
    cout<<fixed<<setprecision(4)<<"contigs="<<ncontig<<" total_bp="<<total<<" mapped_bp="<<mapped<<" covered_bp="<<recovered<<" ref_bp="<<genome
        <<" fraction="<<double(recovered)/max<u64>(1,genome)<<" duplication="<<double(aligned)/max<u64>(1,recovered)
        <<" switches="<<switches<<" incompatible="<<hard<<" edits_per_100kb="<<1e5*errs/max<u64>(1,mapped)<<" approx_NGA50="<<nga50<<" largest="<<maxaln<<'\n';
    for(int i=0;i<(int)names.size();++i)cout<<names[i]<<'\t'<<cov[i]<<'\t'<<all[i]<<'\t'<<double(cov[i])/all[i]<<'\n';
}
