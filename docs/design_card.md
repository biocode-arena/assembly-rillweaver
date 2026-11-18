# Design card: RillWeaver (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.398 | 0.310 |
| metaflye | 0.332 | 0.310 |
| metaspades | 0.512 | 0.393 |
| myloasm | 0.392 | 0.393 |
| megahit | 0.507 | 0.357 |

metaspades and myloasm explain the largest share of this tool's components alone (0.393).

## Outside the library

RUS is 0.107: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 7 unmapped items as explained gives RUS 0.094; counting them as unexplained gives 0.469.

The reference tools score 0.125 to 0.533 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.107, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| read_error_handling | `read_error_handling/graph_based_correction/assembly_guided_read_correction/confident_contig_mapping` | published_in_field | IDBA-UD (Peng et al. 2012) adds a read error correction step in which reads are matched to confident contigs (as summarised by Ayling et al. 2019), DeChat (Liu et al. 2024) corrects nanopore reads with de Bruijn graphs and variant-aware alignment, and LJA (Bankevich et al. 2022) lowers the error rate of HiFi reads with a de Bruijn graph. | long.hpp:274-281; threading.hpp:69-84 |
| coverage_model | `coverage_model/read_set_balancing/kmer_abundance_read_subsampling/unlisted` | published_in_field | Digital normalization (Brown et al. 2012) discards redundant reads to even out coverage, khmer (Crusoe et al. 2015) implements it as normalize-by-median with a per-read coverage estimate from k-mer counts, it was combined with partitioning to assemble soil metagenomes (Howe et al. 2014), and hifiasm-meta (Feng et al. 2022) keeps a read when low percentiles of its k-mer counts are below set thresholds. | long.hpp:106-111; long.hpp:121-130; long.hpp:128-137; long.hpp:120-128; long.hpp:125-130; long.hpp:128-130 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| sequence_overlap_detection | The low-depth short-read branch indexes oriented read prefixes, skips frequent prefix keys and checks the full available overlap for exact agreement. | No method fits exact prefix-seeded verification with frequency-based candidate exclusion. The index is not an FM-index, and a single matching prefix does not constitute seed chaining. |
| graph_model | Within each stage, sparse graph vertices are k-mers selected by a minimum at either end of an internal hash window, and the complete observed substring between consecutive anchors contributes to edge identity. | The sparse family fits, but neither method describes this graph. Nodes are base k-mers rather than chains of minimizers, and the within-k-mer test differs from sampling the long k-mers that win minimizer windows. The short branch also uses uncompressed bases. |
| graph_model | An auxiliary exact-overlap graph yields seed sequences from reciprocal unambiguous chains of corrected low-depth short reads. | The overlap-graph family fits, but reciprocal unambiguous extension alone establishes neither longest-overlap selection at each end nor string-graph transitive reduction. |
| repeat_and_path_resolution | Spanning molecules can join ends with observed intervening sequence, with long-read joins requiring reciprocal end choices, consistent placements and agreement on the insert or terminal overlap. | No method covers a sequence-filled end join that need not traverse an identified graph repeat. The resulting sequence is contiguous, so the scaffolding slot does not apply. |
| repeat_and_path_resolution | The assembler emits intervals from earlier unitigs, short-read overlap chains or corrected long molecules when those intervals are missing from the final graph-derived draft. | No path-selection method covers adding intervals absent from the final graph. Unitig extraction only spells paths present in that graph. |
| strain_and_variant_handling | The short-read branch breaks a contig between opposing local allele signals when neither a read nor a concordant mate pair supports the combination. | No variant-separation method covers a protective contig cut alone. The cut neither labels reads by haplotype nor reconstructs phased strain sequences. |
| consensus_and_polishing | Before alignment-based polishing, the long-read branch expands compressed contig bases using weighted run-length observations pooled by oriented k-mer context and offset. | No method describes context-pooled run-length reconstruction. The compressed path already contains base identities, and this first pass can recover lengths without a read-to-contig alignment pileup. |

Slots in which the mapping found no component: sequence_overlap_detection, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6.2-astra, prompt version extraction_v2, 145 anchors checked against the source.
- Mapper: gpt-6.2-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
