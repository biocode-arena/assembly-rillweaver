// Uneven-depth paired reads from the provided development FASTAs.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
extern "C" { void* gzopen(const char*,const char*);int gzwrite(void*,const void*,unsigned);int gzclose(void*);int gzbuffer(void*,unsigned); }
int main(int argc,char** argv){
    if(argc<4){cerr<<"simulate_pairs <directory> <max bp per reference> <reference.fa> ...\n";return 2;}
    filesystem::path dir=argv[1];int crop=stoi(argv[2]);filesystem::create_directories(dir/"refs");
    double chimera_rate=getenv("PAIR_CHIMERA")?stod(getenv("PAIR_CHIMERA")):.011;
    mt19937_64 rand(231731);uniform_real_distribution<double> prob(0,1);
    normal_distribution<double> library(210,53);
    const string dna="ACGT";auto rc=[&](string s){reverse(s.begin(),s.end());for(char& b:s){auto c=dna.find(b);b=c<4?dna[c^3]:'N';}return s;};
    vector<string> refs;vector<double> weights;double goal=0;
    double depths[]={38,70,28,58,7,48,66,85};
    for(int i=3;i<argc;++i){
        ifstream f(argv[i]);string s,line,best;
        while(getline(f,line)){if(line.empty())continue;if(line[0]=='>'){if(s.size()>best.size())s.swap(best);s.clear();}else s+=line;}
        if(s.size()>best.size())best.swap(s);if(best.size()<500)return 1;
        int pos=max(0,((int)best.size()-crop)/3);s=best.substr(pos,crop);
        auto name="region_"+to_string(i-3);
        ofstream out(dir/"refs"/(name+".fna"));out<<'>'<<name<<'\n'<<s<<'\n';
        double v=s.size()*depths[(i-3)%8];weights.push_back(v);goal+=v;refs.emplace_back(std::move(s));
    }
    discrete_distribution<int> choose(weights.begin(),weights.end());
    string adapter[2];for(auto& a:adapter)for(int j=0;j<170;++j)a+=dna[rand()%4];
    void* out[2]={gzopen((dir/"r1.fastq.gz").c_str(),"wb1"),gzopen((dir/"r2.fastq.gz").c_str(),"wb1")};
    for(auto* f:out)gzbuffer(f,1<<18);
    uint64_t done=0,serial=0;string previous;
    while(done<(uint64_t)goal){
        string fragment;
        if(!previous.empty() && prob(rand)<.027)fragment=previous;
        else {
            int r=choose(rand),len=clamp((int)library(rand),52,480);
            auto& s=refs[r];int pos=rand()%(s.size()-len+1);
            fragment=s.substr(pos,len);
            if(prob(rand)<chimera_rate){int split=15+rand()%(len-30);auto& other=refs[choose(rand)];string tail=other.substr(rand()%(other.size()-len),len-split);if(rand()&1)tail=rc(tail);fragment.replace(split,string::npos,tail);}
            if(rand()&1)fragment=rc(fragment);
            previous=fragment;
        }
        done+=fragment.size();++serial;
        for(int mate=0;mate<2;mate++){
            string s=(mate?rc(fragment):fragment)+adapter[mate],q(151,'I');s.resize(151);
            double scale=.4+1.5*prob(rand);
            for(int p=0;p<151;++p){
                double err=(.0008+.010*pow(p/150.,3))*(1+.5*mate)*scale;
                if(prob(rand)<.016)err*=8;
                if(prob(rand)<err){auto c=dna.find(s[p]);s[p]=c<4?dna[(c+1+rand()%3)%4]:'N';}
                q[p]=char(33+clamp((int)(-10*log10(err)),4,40));
            }
            auto rec="@fragment_"+to_string(serial)+"\n"+s+"\n+\n"+q+"\n";
            if(gzwrite(out[mate],rec.data(),rec.size())!=(int)rec.size())return 1;
        }
    }
    for(auto* f:out)if(gzclose(f))return 1;
    ofstream manifest(dir/"manifest.tsv");manifest<<"sample\ttech\tfiles\nsimulation\tillumina\tr1.fastq.gz,r2.fastq.gz\n";
    cerr<<serial<<" read pairs, "<<serial*302<<" bases\n";
}
