#include "short.hpp"
#include "long.hpp"
#include "spectrum.hpp"
#include "witness.hpp"
#include "short_finish.hpp"
#include "supplement.hpp"
#include "extension.hpp"

namespace rw {
vector<Unitig> assemble_short(const vector<Sample>& samples) {
    Bank bank(true);
    vector<Mate> mates;
    load_short(bank,samples,&mates);
    if(!bank.size())return {};
    deduplicate_templates(bank,mates);
    report("Loaded "+std::to_string(bank.size())+" short reads, "+std::to_string(bank.bases)+" bases");
    Spectrum spectrum(bank);
    report("Counted short-read 21-mers");
    Bank corrected=correct_short(bank,spectrum);
    Params par;
    vector<Unitig> backup;
    auto units=short_graph(corrected,par,bank,mates,backup);
    std::pair<int,int> insert_range{100,650};
    auto extras=supplemental_paths(backup,units);
    vector<Unitig>().swap(backup);
    u32 port=2*renumber(units);
    report("Checking "+std::to_string(extras.size())+" uncovered short-read paths");
    for(auto& e:extras){e.a=port;e.b=port+2;port+=4;units.emplace_back(std::move(e));}
    validate_short(units,bank,bank.size(),mates,spectrum,&insert_range);
    grow_short_ends(units,corrected,spectrum);
    corrected=Bank();
    drop_contained(units,false);
    finish_short_overlaps(units,bank,mates,insert_range);
    if(units.empty()) {
        Unitig e;e.seq=longest_read(bank);units.emplace_back(std::move(e));
    }
    return units;
}
void write_contigs(vector<Unitig>& units,const char* path) {
    std::sort(units.begin(),units.end(),[](const auto& a,const auto& b){return a.seq.size()>b.seq.size();});
    size_t minimum=units.empty()?200:std::min<size_t>(200,units.front().seq.size());
    std::ofstream out(path);
    if(!out)throw std::runtime_error("Cannot open output FASTA");
    size_t serial=0;
    for(const auto& e:units) {
        size_t n=e.seq.size();
        if(!n || n<minimum)continue;
        out<<">rill_"<<++serial<<'\n';
        for(size_t i=0;i<n;i+=80) {
            out.write(e.seq.data()+i,std::min<size_t>(80,n-i));
            out.put('\n');
        }
    }
    out.close();
    if(!out)throw std::runtime_error("Error writing FASTA");
    report("Wrote "+std::to_string(serial)+" contigs");
}
}
int main(int argc,char** argv) {
    using namespace rw;
    try {
        if(argc!=5)throw std::runtime_error("Expected manifest, output, threads and work directory");
        int threads=std::stoi(argv[3]);
        if(threads<1)throw std::runtime_error("Thread count must be positive");
        omp_set_dynamic(0);omp_set_num_threads(threads);
        auto samples=read_manifest(argv[1]);
        auto short_units=assemble_short(samples);
        Params par;
        auto units=long_graph(samples,par);
        if(units.empty())units=std::move(short_units);
        else if(!short_units.empty()) {
            for(auto& e:short_units)units.emplace_back(std::move(e));
            drop_contained(units,false);
        }
        write_contigs(units,argv[2]);
        return 0;
    } catch(const std::exception& e) {
        std::fprintf(stderr,"RillWeaver: %s\n",e.what());return 1;
    }
}
