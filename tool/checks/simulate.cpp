// Build a development fixture solely from the provided FASTA files.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
int main(int argc,char** argv){
    if(argc<4){cerr<<"simulate <output_dir> <length_per_genome> <reference.fa> ...\n";return 2;}
    filesystem::path dst=argv[1];int crop=stoi(argv[2]);filesystem::create_directories(dst/"refs");
    double coverage_scale=getenv("SIM_DEPTH")?stod(getenv("SIM_DEPTH")):1;
    double error_scale=getenv("SIM_ERROR")?stod(getenv("SIM_ERROR")):1;
    mt19937_64 gen(731);uniform_real_distribution<double> unif(0,1);
    lognormal_distribution<double> lens(log(4400),.65);
    bool local_quality=getenv("SIM_LOCAL_QUALITY")!=nullptr;
    struct Read {int quality;string sequence,qualities;};
    vector<string> refs;vector<Read> reads;
    const double depths[]={14,34,26,62,10,22,95,48};
    const string dna="ACGT";
    for(int a=3;a<argc;a++){
        ifstream in(argv[a]); string line,s,longest;
        while(getline(in,line)){if(line.empty())continue;if(line[0]=='>'){if(s.size()>longest.size())longest.swap(s);s.clear();}else s+=line;}
        if(s.size()>longest.size())longest.swap(s);if(longest.empty())return 1;
        int start=max(0,(int(longest.size())-crop)/3);s=longest.substr(start,crop);
        int rid=refs.size();refs.push_back(s);ofstream f(dst/"refs"/("segment_"+to_string(rid)+".fna"));
        f<<">segment_"<<rid<<'\n'<<s<<'\n';
        uint64_t goal=uint64_t(coverage_scale*depths[rid%8]*s.size()),done=0;
        while(done<goal){
            int len=min((int)s.size(),clamp(int(lens(gen)),550,24000));
            int pos=gen()%(s.size()-len+1);
            string sample=s.substr(pos,len);
            if(unif(gen)<0.004&&rid){int r=gen()%rid;sample+=refs[r].substr(gen()%(refs[r].size()-1000),1000);}
            if(gen()&1){reverse(sample.begin(),sample.end());for(char& c:sample){auto j=dna.find(c);c=(j<4)?dna[j^3]:'A';}}
            double scale=error_scale*(.40+1.9*pow(unif(gen),2.5));
            string out,qualities;out.reserve(sample.size()+100);
            int change=0,local_q=0;double local=scale;
            for(int i=0;i<(int)sample.size();){
                if(local_quality && i>=change) {
                    local=scale*(.25+3.5*pow(unif(gen),3));
                    local_q=clamp(int(-10*log10(.027*local))+int(gen()%5)-2,3,40);
                    change=i+30+gen()%145;
                }
                size_t before=out.size();
                int j=i+1;while(j<(int)sample.size()&&sample[i]==sample[j])j++;
                int run=j-i;char b=sample[i];int bi=dna.find(b);if(bi<0||bi>3)bi=0;
                if(unif(gen)<.005*local){b=dna[(bi+1+gen()%3)%4];}
                if(unif(gen)<.004*local)out+=dna[gen()%4];
                double slip=(run==1?.005:run==2?.025:run==3?.075:run==4?.15:.28)*local;
                if(unif(gen)<slip)run+=unif(gen)<(run>=3?.72:.50)?-1:1;
                out.append(max(0,run),b);i=j;
                if(local_quality)qualities.append(out.size()-before,char(33+local_q));
            }
            int q=clamp(int(-10*log10(.027*scale)),5,35);
            done+=len;reads.push_back({q,std::move(out),std::move(qualities)});
        }
    }
    shuffle(reads.begin(),reads.end(),gen);
    for(size_t i=0;i<reads.size();i++){
        auto& read=reads[i];cout<<"@dev_"<<i<<'\n'<<read.sequence<<"\n+\n";
        if(local_quality)cout<<read.qualities;
        else cout<<string(read.sequence.size(),char(33+read.quality));
        cout<<'\n';
    }
    ofstream m(dst/"manifest.tsv");m<<"sample\ttech\tfiles\nsimulation\tont\treads.fastq.gz\n";
}
