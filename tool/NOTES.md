# HelixForge 0.1.0

## Algorithm

HelixForge is an original CPU-only metagenome assembler with separate short- and long-read paths.

For Illumina reads, it builds a canonical 31-mer de Bruijn graph. The first FASTQ pass updates three two-bit saturating counters per canonical k-mer in a compact counting filter. The second pass inserts only filter-supported candidates into an exact open-addressed table; exact count 2 is the solid threshold and therefore removes filter false positives. A further pass detects short weak-k-mer runs, tests single-base substitutions against the solid table, and lets corrected, graph-anchored reads corroborate missing k-mers. Cleaning removes dead-end tips of at most 180 nodes and lower-supported short reconvergent bubbles. Maximal paths are traversed in both orientations with canonical visitation suppressing reverse-complement duplicates. At a remaining branch, a uniquely highest-count predecessor/successor may continue the path; tied branches stop. Contigs shorter than 500 bp are omitted.

For HiFi and ONT reads, sequences are packed at two bits per base. HelixForge samples canonical end anchors (k=19 for HiFi, k=15 for ONT), retaining at most 64 per 10 kb end. Prefix anchors are grouped by a five-pass radix sort. Consistent suffix-prefix anchor offsets vote for overlaps; an overlap needs at least three votes, at least 2 kb overlap, and must extend both reads. Strand-symmetric candidates are greedily selected subject to one incoming and one outgoing edge per oriented read end. Layouts are spelled from source reads. To limit duplicate coverage from disconnected layouts, supported anchor diversity estimates a one-copy output target, and layouts adding novel supported anchors are preferred before deterministic target filling. There is no long-read consensus polishing.

No stage uses a GPU. The CPU thread argument is used by long-read overlap voting. The current short-read graph stages are single-threaded.

## Workflow

`run.sh <manifest.tsv> <out.fa> <threads>` validates its arguments and invokes the locally built executable. `helixforge.cpp` parses the tab-separated manifest, resolves FASTQ paths relative to the manifest, and streams plain FASTQ directly or FASTQ.GZ through the system `gzip -dc`. A manifest must contain only one technology, although it may contain multiple libraries of that technology.

Illumina stages are counting-filter construction, exact solid-k-mer counting, anchored read correction/graph repair, tip and bubble cleaning, abundance-aware graph compaction, and FASTA emission. Long-read stages are packed loading and end sketching, radix grouping, parallel overlap voting, nonconflicting layout selection, anchor-novelty copy control, and FASTA emission. The requested `out.fa` is the only output file. Intermediates are in memory.

Submission files are `run.sh`, `build.sh`, `helixforge.cpp`, `tool.json`, and this `NOTES.md`. `build.sh` compiles `helixforge.cpp` with `g++ -O3 -DNDEBUG -std=c++17 -pthread -march=native` into `helixforge` inside the copied tool directory.

## References

No existing assembler, assembly-evaluation implementation, source code, or library was copied or invoked. General algorithmic background came from:

- Pevzner PA, Tang H, Waterman MS. An Eulerian path approach to DNA fragment assembly. PNAS 98(17), 2001. doi:10.1073/pnas.171285098.
- Roberts M et al. Reducing storage requirements for biological sequence comparison. Bioinformatics 20(18), 2004. doi:10.1093/bioinformatics/bth408.

## Development results

The final short-read choice was developed only with `../dev/mini/manifest.tsv` and its supplied references. Commands used for the selected k=31 run and the local proxy calculation were:

```text
./assemble/build.sh
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv dev-mini-v5.fa 8
awk '/^>/{if(n)print n;n=0;next}{n+=length($0)}END{print n}' dev-mini-v5.fa | sort -n > dev-v5.lengths
awk '{a[NR]=$1;s+=$1;if($1>=2000)cc+=$1*($1<50000?$1:50000)}END{h=s/2;for(i=NR;i>=1;i--){c+=a[i];if(!p&&c>=h){p=1;n50=a[i]}}print NR,s,n50,a[NR],cc/(50000*s)}' dev-v5.lengths
python3 dev_eval.py dev-mini-v5.fa
```

That assembly took 225.22 s wall time with maximum RSS 1,150,556 KiB. It contained 15,165 contigs and 13,279,134 bp; N50 was 872 bp and the longest contig was 14,145 bp. The raw, unsplit capped-contiguity calculation was 0.00755393. The local exact-31-mer proxy found 41.9692% of supplied reference k-mer positions and an output-observation/reference-hit duplication proxy of 0.985825. These are not MetaQUAST metrics.

A measured k=21 comparison used:

```text
./assemble/build.sh
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv dev-mini-k21.fa 8
python3 dev_eval.py dev-mini-k21.fa
```

It took 211.72 s, produced 12,019,828 bp with N50 856 bp, recovered 37.7804% by the same exact-31-mer proxy, and had raw capped contiguity 0.0061088. Therefore k=31 was retained.

No development long-read library was supplied. For an implementation smoke test only, `dev_make_long.py` deterministically sampled 2,200 error-free 9--13 kb reads from the supplied `Bacillus_subtilis.fna`; this uses supplied development truth but is substantially easier than real HiFi or ONT data. Commands were:

```text
python3 dev_make_long.py
./assemble/build.sh
/usr/bin/time -v ./assemble/run.sh dev-long-manifest.tsv dev-long-final.fa 8
python3 dev_eval.py dev-long-out-v8.fa
```

The final long-read run took 0.40 s with maximum RSS 24,252 KiB. It wrote 90 contigs and 4,288,759 bp, with N50 52,039 bp and longest contig 125,758 bp. Exact reference-k-mer recovery for the sampled chromosome was 95.5%, and the output-observation/reference-hit duplication proxy was 1.1096. The proxy script was kept outside `assemble/` and is not part of the submission.

MetaQUAST correctness, corrected contiguity, misassemblies, mismatch/indel rate, read mapping, and official assembly quality were not measured because MetaQUAST and the official mapper are absent from the sandbox. Large 500- and 1,000-genome runtime/RAM were not measured because those inputs were not supplied. Real HiFi and ONT quality were not measured because no such development reads were supplied.

## Limits

The exact short-read table scales with the number of repeated 31-mers. Its power-of-two allocation can require roughly 40 GB for a 40 Gbp high-diversity library and roughly 80 GB for an 80 Gbp library. Short-read work is currently single-threaded and may be slower than mature parallel assemblers. A single k cannot resolve all repeats or closely related strains; abundance-based continuation can choose the wrong arm where coverage is noisy, while tied branches fragment.

Long-read storage scales with total input bases plus retained anchors. Consensus polishing is absent, so source-read substitutions and indels remain in contigs; this is especially limiting for noisy ONT reads. Repeats lacking unique end anchors fragment, while repeated anchors can cause a false layout. The empirically calibrated anchor-diversity copy-control factor may under- or over-estimate unusual genomes or low-depth eukaryotes. Mixed-technology coassembly is unsupported. Only DNA on CPU is implemented.
