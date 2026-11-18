# RillWeaver 0.1.0

RillWeaver assembles paired Illumina reads and unpaired ONT or HiFi reads on the CPU. It takes a manifest, an output FASTA path and a thread count. It pools rows within the short-read and long-read groups. For a manifest containing both groups, it assembles each group and removes near-contained contigs from the combined output.

```bash
./assemble/build.sh
./assemble/run.sh ../dev/mini/manifest.tsv contigs.fa 8
```

The offline build uses C++17, OpenMP and the system zlib runtime. FASTQ paths resolve relative to the manifest and can name plain or gzip-compressed files. The reader accepts wrapped sequence and quality lines. Workers keep sequence and graph intermediates in memory. The entry point stages the output in a private directory under the caller's working directory. The default minimum reported length is 200 bp. If the entire assembly is shorter, the longest available sequence is retained.

## Sequence graph

The assembler builds a sparse bidirected nucleotide graph. Each vertex represents a full odd-length k-mer centered on a closed syncmer. A canonical 9-mer hash ranks positions in the syncmer window. A center qualifies when the minimum occurs at either end. Consecutive selected centers in the same read supply an edge spelled by the complete sequence between and including the two k-mers.

Workers count canonical edge fingerprints in hash partitions. A representative packed read and offset retain each edge's spelling. Sorting endpoint fingerprints produces the adjacency array. The assembler compacts nonbranching walks, prunes weak tips and short competing paths using neighboring coverage, and recompacts the graph. An unresolved fork terminates a unitig.

## Illumina

A 10-mer seed proposes mate overlaps. The full overlap, base qualities and next-best placement determine whether to merge a pair. A merge also removes adapter read-through when both reads extend beyond the fragment. The assembler retains mate IDs for unmerged pairs and collapses sequence-identical templates after checking their bases.

A reversible 42-bit permutation indexes the exact canonical 21-mer spectrum. Four-bit saturating counts guide repair of weak sequence. The corrector compares alternate bases across overlapping words, trims weak termini and follows competing extensions to identify chimeric junctions. The median support of each fragment guides singleton retention.

At low depth, an oriented prefix index finds exact fragment dovetails of at least 27 bases. Containment, transitive extension checks and reciprocal agreement yield paths that can seed the graph. The usual graph labels are k = 61 and 109, with shorter labels for shorter libraries. Earlier unitigs carry sequence into the longer graph. Lower-k and overlap paths also contribute supported intervals missing from the longer-context draft.

A repeat can be traversed when unique flanks show a consistent one-to-one assignment on spanning fragments or mate pairs. Two agreeing fragments can also bridge graph tips. A single fragment needs an exact overlap of at least 42 bases between the tips. Final checks map the original templates to the draft, estimate the insert distribution from confidently placed mates, and inspect clipped alignments and allele combinations. At weakly spanned junctions, conflicting tetranucleotide profiles on the two flanks provide additional evidence for splitting. The assembler learns these profiles from the current assembly and requires more independent flank evidence where depth permits it. Consistent overhangs can extend exposed ends. Final contig overlaps require independent templates reaching outside the shared sequence on both sides. An anchored edit-distance check removes near-contained paths.

## ONT and HiFi

The assembler packs raw bases and quantizes local quality into four levels. It ranks molecules by mean expected accuracy and length. A counter samples canonical 19-mers from homopolymer-compressed reads. A molecule can be retained when it covers a sufficiently underrepresented interval, even when most of its sequence is abundant. Selected raw reads and their variable-quality tracks are compacted in place. A variable-quality input can require up to two additional bits per raw base during loading.

The first graph uses 33-base homopolymer-compressed labels. Unique 23-mer seeds place read intervals on unitigs, and bounded alignment verifies proposed sequence corrections. Two more graphs use corrected reads and earlier paths at k = 141 and 501. Their syncmer windows have 31 and 43 positions, respectively. The longer labels distinguish copies that share a shorter repeat. Spanning molecules can resolve balanced repeat branches.

Unique 23-mer clusters near contig ends identify molecules crossing gaps. Reciprocal agreement, exact terminal matches and agreement on gap length and sequence determine joins. The usual minimum is three molecules, rising to five for circular closures and gaps longer than 6,000 compressed bases. Earlier unitigs and high-ranked molecule intervals can restore uncovered sequence. The assembler checks these intervals against the draft and looks for conflicting placements of original molecules before polishing.

Exact 25-mer contexts assign raw run-length observations to the draft. A final anchored alignment pass votes on substitutions, short insertions, deletions and homopolymer lengths across the assembly. Run-length and base votes use local quality when it varies along a molecule.

## Development measurements

The real paired sample contains 661,773 pairs and 199,855,446 raw bases. The other inputs below are simulations drawn solely from the supplied development references. The large fixtures sample the longest chromosome in each of eight reference FASTAs, totaling 30,825,034 reference bases. The small long-read fixtures sample eight 350 kbp regions. The real-sample comparison includes every record in its supplied reference FASTAs.

Our checker evaluates contigs of at least 500 bp. It chains unique sampled 21-mers to the reference, extends matching ends, and counts edits between anchors. Recovery is the fraction of reference bases covered by the union of alignments. Duplication is aligned reference span divided by that union. A switch requires two alignments of at least 250 bp with incompatible reference coordinates or strands. The last switch count is the subset that resists local realignment at a 3% edit threshold. Repeated sequence without unique anchors can escape this comparison. A contig crossing a circular chromosome origin can count as a switch. The aligned N50 below uses half the combined reference length as its target.

| Development input | Raw Gbp | Recovery | Duplication | Switches / incompatible | Edits per 100 kbp | Aligned N50 / largest (kbp) | Wall (s) | Peak RSS (GiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Supplied paired Illumina | 0.200 | 71.76% | 1.0114 | 45 / 32 | 14.52 | 0.857 / 14.024 | 20.08 | 1.86 |
| Paired simulation with 18% chimeric fragment generation | 0.519 | 98.26% | 1.0006 | 1 / 1 | 0.75 | 63.762 / 358.611 | 13.21 | 0.97 |
| Scaled paired simulation | 2.146 | 97.74% | 1.0003 | 3 / 1 | 0.71 | 56.032 / 395.771 | 66.89 | 3.36 |
| Long-read simulation | 0.109 | 99.67% | 1.0001 | 0 / 0 | 5.09 | 348.428 / 349.474 | 3.34 | 0.30 |
| Lower-depth, noisier long reads | 0.038 | 97.51% | 1.0048 | 0 / 0 | 554.29 | 10.629 / 343.859 | 1.76 | 0.30 |
| Variable-quality long reads | 0.049 | 98.11% | 1.0033 | 1 / 1 | 194.95 | 46.792 / 349.193 | 2.43 | 0.29 |
| Scaled long-read simulation | 16.013 | 99.18% | 1.0004 | 8 / 0 | 1.12 | 704.008 / 1868.906 | 119.75 | 3.87 |

The clean release build took 17.94 s. Each table row is one end-to-end assembly run at eight threads. On the supplied paired sample, per-reference recovery ranged from 56.40% to 88.57%.

The benchmark supplies the official MetaQUAST results and comparisons with other assemblers. The scaled fixtures contain bacterial chromosomes. The hidden communities also contain eukaryotic sequence, which can change graph size, coverage and run time. Long-read simulations use a finite error model and linear sampling. The largest long-read fixture has constant quality within each molecule, making its quality strings particularly compressible. Its wall time and memory use depend on that property. The local-quality fixture exercises changing quality and error rates along each molecule. HiFi received an input and execution check using simulated long reads. An independently sequenced HiFi community was unavailable here.

## Measured design tradeoffs

- On the supplied paired sample, a single-k graph recovered 18.78% in 12.68 s. Mate merging and a second graph raised recovery to 60.80%, with 346 alignment switches. Spectral correction raised recovery to 71.49% and reduced switches to 252.
- On the same sample, accepting end overlaps with one flanking template yielded 75.05% recovery and 116 switches in one revision. Requiring independent templates and checking weakly spanned transitions traded some recovery for fewer switches.
- On the 108.99 Mbp long-read simulation, a k = 45 graph with run-length voting recovered 95.47% in 1.10 s. A corrected k = 161 graph raised recovery to 98.25% in 1.45 s. On the 16.01 Gbp simulation, whole-assembly polishing reduced estimated edits from 9.14 to 0.28 per 100 kbp before long-contig gap filling was added.
- In the variable-quality 49.10 Mbp simulation, the revision with local quality weighting and preserved terminal runs recovered 98.11% at 194.95 edits per 100 kbp. The preceding revision recovered 97.90% at 239.63 edits per 100 kbp.
- A fourth long-read graph at k = 1101 yielded 99.19% recovery and a duplication ratio of 1.0011 on the large fixture. It also introduced an incompatible switch on the 108.99 Mbp fixture. The submitted long-read pipeline ends at k = 501.

## Development commands

The following commands compile the independent development checker and fixture generators. Only their source is included in the tool directory. The generated reads, cropped references, timings, alignments and FASTAs live in the development working directory.

```bash
mkdir -p checks
g++ -O3 -std=c++17 assemble/checks/measure.cpp -o checks/measure
g++ -O3 -std=c++17 assemble/checks/simulate.cpp -o checks/simulate
g++ -O3 -std=c++17 assemble/checks/simulate_pairs.cpp -l:libz.so.1 -o checks/simulate_pairs
mkdir -p sim simlow simlocal simdeeplong
./checks/simulate sim 350000 ../dev/mini/refs/*.fna | gzip -1 >sim/reads.fastq.gz
SIM_DEPTH=0.35 SIM_ERROR=2.6 ./checks/simulate simlow 350000 ../dev/mini/refs/*.fna | gzip -1 >simlow/reads.fastq.gz
SIM_LOCAL_QUALITY=1 SIM_DEPTH=0.45 SIM_ERROR=2.2 ./checks/simulate simlocal 350000 ../dev/mini/refs/*.fna | gzip -1 >simlocal/reads.fastq.gz
SIM_DEPTH=13.82 ./checks/simulate simdeeplong 10000000 ../dev/mini/refs/*.fna | gzip -1 >simdeeplong/reads.fastq.gz
./checks/simulate_pairs simshort 350000 ../dev/mini/refs/*.fna
./checks/simulate_pairs simfullshort 10000000 ../dev/mini/refs/*.fna
PAIR_CHIMERA=0.18 ./checks/simulate_pairs simmixed 900000 ../dev/mini/refs/*.fna
```

The release measurements use a clean source copy, eight threads and a separate untimed call to the checker. Each assembly time includes decompression, correction, graph construction, validation and FASTA output.

```bash
mkdir -p 'checks/rebuild/run dir'
cp -a assemble 'checks/rebuild/source tree'
test ! -e 'checks/rebuild/source tree/rillweaver'
/usr/bin/time -f 'wall=%e rss_kib=%M' -o clean-build.time 'checks/rebuild/source tree/build.sh' >clean-build.stdout 2>clean-build.log
for spec in '../dev/mini release-mini' 'simmixed release-paired-chimeric' 'simfullshort release-paired-scale' 'sim release-ont-crop' 'simlow release-ont-noisy' 'simlocal release-ont-local' 'simdeeplong release-ont-scale'; do
    read -r dataset label <<< "$spec"
    /usr/bin/time -f 'wall=%e rss_kib=%M' -o "$label.time" 'checks/rebuild/source tree/run.sh' "$dataset/manifest.tsv" "$label.fa" 8 >"$label.stdout" 2>"$label.log"
    SHOW_SWITCHES=1 ./checks/measure "$label.fa" "$dataset"/refs/*.fna >"$label.metrics" 2>"$label.switches"
    head -1 "$label.metrics"
done
```

The interface checks use a bounded subset of the same reads. They exercise wrapped FASTQ with CRLF, filenames containing spaces, mixed technologies, multiple long-read files, the single-read fallback and execution from a separate working directory. The address and undefined-behavior sanitizer runs completed successfully. On the supplied paired sample and the 108.99 Mbp long-read simulation, the four-thread instrumented build produced byte-identical FASTA to the eight-thread release build. The one-thread standalone invocation and the four-thread prebuilt invocation in the separate test directory also produced identical FASTA.

```bash
python3 assemble/checks/io_fixture.py ../dev/mini/manifest.tsv simlocal/reads.fastq.gz 'checks/io fixtures'
g++ -std=c++17 -O1 -g1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fopenmp assemble/assembler.cpp -o checks/sanitized-final -l:libz.so.1
for spec in 'checks/io fixtures/mixed.tsv' 'checks/io fixtures/hifi.tsv' 'checks/io fixtures/single.tsv' sim/manifest.tsv ../dev/mini/manifest.tsv; do
    case "$spec" in
        'checks/io fixtures/mixed.tsv') label=mixed ;;
        'checks/io fixtures/hifi.tsv') label=hifi ;;
        'checks/io fixtures/single.tsv') label=single ;;
        sim/manifest.tsv) label=long ;;
        *) label=mini ;;
    esac
    ASAN_OPTIONS=detect_leaks=0 ./checks/sanitized-final "$spec" "checks/$label.final-san.fa" 4 "$PWD" >"checks/$label.final-san.stdout" 2>"checks/$label.final-san.log"
    tail -1 "checks/$label.final-san.log"
done
work_dir=$PWD
(
    cd 'checks/rebuild/run dir'
    "$work_dir/assemble/run.sh" "$work_dir/checks/io fixtures/hifi.tsv" "$work_dir/checks/hifi-standalone.fa" 1 >"$work_dir/checks/hifi-standalone.stdout" 2>"$work_dir/checks/hifi-standalone.log"
    '../source tree/run.sh' "$work_dir/checks/io fixtures/hifi.tsv" "$work_dir/checks/hifi-built.fa" 4 >"$work_dir/checks/hifi-built.stdout" 2>"$work_dir/checks/hifi-built.log"
)
cmp checks/hifi-standalone.fa checks/hifi-built.fa
test ! -e assemble/rillweaver
```

## Research references

- Sequence graphs and read paths draw on the Eulerian assembly formulation. [Pevzner, Tang and Waterman, An Eulerian path approach to DNA fragment assembly](https://pmc.ncbi.nlm.nih.gov/articles/PMC55524/)
- Dovetail overlaps and redundant extensions draw on the string graph formulation. [Myers, The fragment assembly string graph](https://pubmed.ncbi.nlm.nih.gov/16204131/)
- The center-selection rule uses closed syncmers. [Edgar, Syncmers are more sensitive than minimizers for selecting conserved k-mers](https://doi.org/10.7717/peerj.10805)
- Read selection uses k-mer support as a measure of redundancy. [Brown et al., A Reference-Free Algorithm for Computational Normalization of Shotgun Sequencing Data](https://arxiv.org/abs/1203.4802)
- Sparse long-read graphs motivated sampling a sequence graph while retaining its nucleotide edge labels. [Ekim, Berger and Chikhi, Minimizer-space de Bruijn graphs](https://pmc.ncbi.nlm.nih.gov/articles/PMC8562525/)
- The use of tetranucleotide profiles as population evidence draws on community sequence-signature analysis. [Dick et al., Community-wide analysis of microbial genome sequence signatures](https://doi.org/10.1186/gb-2009-10-8-r85)
- Input uses the system gzip stream interface. [zlib manual](https://zlib.net/manual.html)
