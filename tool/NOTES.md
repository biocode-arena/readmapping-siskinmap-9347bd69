# Siskinmap 0.1.0

Siskinmap maps Illumina read pairs, and in separate runs or manifest rows ONT or HiFi reads, to a reference
FASTA and writes plain SAM. It is C++17 with no dependency beyond the compiler, the standard library and
pthreads. It contains no fitted constants from outside, no weights and no prebuilt code.

Its main idea: reads that fit several repeat copies equally well are not settled one by one. They wait until all
other reads are placed, and are then judged against the *sequenced individual*, whose alleles in each repeat copy
are inferred from the reads during the run.

## Algorithm

### Seeds and index

- Seeds are open syncmers [1]: a k-mer is selected when its central canonical s-mer has the smallest rank of all its
  s-mers. The choice depends on the k-mer alone and is the same on both strands.
- Illumina uses k=17, s=15 (one seed in three positions) below 200 Mb, k=19, s=17 below 1 Gb and k=21, s=17 above.
  HiFi uses k=19 or 21 with s=k-8; ONT uses k=15 or 17 with s=k-6 (the larger k above 100 Mb).
- An invertible hash of the k-mer selects a bucket. Each 8-byte entry holds the rest of the hash, the position and the
  strand, so a lookup is exact and needs no comparison with the reference.

### Illumina, first pass

1. *Pilot.* The first 8,192 pairs are mapped with default costs. Confident pairs then give a mismatch cost for each
   base quality, gap costs and the template-length distribution. Later costs are log-odds in phred units.
2. *Candidates.* Seed hits are grouped by diagonal. Loci with at least 30 % of the best seed support are kept.
3. *Verification.* Each locus is compared without gaps using SIMD, and the best-scoring segment is taken from the
   mismatch list (maximum-subarray scan [2]). Only when clipped bases could be regained does a banded affine-gap local
   alignment run [3,4]. It works over anti-diagonals [5] in 16 or 32 lanes, with a bonus for reaching a read end.
4. *Pairing.* Every pair of candidates gets a posterior from both alignment scores and the template length. Improper
   pairs pay a fixed cost, and a null term stands for sequence missing from the reference. A missing mate is searched
   next to its partner by voting on diagonals with exact 8-mers. MAPQ is the phred-scaled posterior error [6,7].

### Illumina, donor-aware second pass

Pairs with a mate below MAPQ 30 and more than one candidate are deferred with their candidates.

1. *Evidence.* Confident reads inside repeated sequence contribute allele counts, gaps and coverage for each position.
2. *Genotypes.* For each variable position a posterior over the ten diploid genotypes gives the probability of each
   base in a read from that copy. Rates of homozygous, heterozygous and two-allele sites and the error rate are fitted
   by expectation-maximisation [8] on positions with coverage of at least 4. When fewer than 5,000 positions qualify,
   rates derived from the pilot are used instead.
3. *Rounds.* Deferred pairs are re-scored against these probabilities, leaving out their own contribution. Pairs that
   become confident contribute evidence in turn. Only pairs near changed evidence are revisited. The trust threshold is
   MAPQ 20 at first, then 13.
4. *Block moves.* Rounds can assign a whole stretch to the wrong copy, a stable but suboptimal state. Mates that
   disagree about the copy reveal where this happens. Siskinmap then exchanges the assignments of a stretch between two
   copies, choosing its ends from a profile of predicted gains, or withdraws a stretch and lets it grow back from its
   surroundings. Each move is a transaction: it is kept only if the total log-likelihood rises by at least 15 phred
   units after re-scoring, and undone otherwise. At most 400 moves are tried, and no new one starts once they have
   re-scored three million pairs (or 20 times the number of deferred pairs, if that is more).

MAPQ of deferred pairs is capped at 45, because it depends on inferred alleles.

Using variants between copies, or the placement of other reads, to resolve multi-mapping reads is an established idea
[9,10]. The particular combination here (deferred pairs, a run-time diploid model with leave-one-out scoring, and
transactional exchanges between copies) was designed for this tool.

### ONT and HiFi

Seed anchors are sorted by strand and position and chained by dynamic programming with a gap cost [11], within one
contig. Up to six chains scoring at least 80 % of the best are aligned: stretches between anchors by a banded affine
kernel, read ends by extension in 400-base blocks. MAPQ is the score difference between the best locus and the best
other locus, limited to 60 and reduced for chains with fewer than four anchors.

### Determinism

There is no random number generator. Equal scores are resolved by a hash of the read name. Batches are written in
input order, and evidence is counted in integers, so results do not depend on scheduling or on the thread count.

## Workflow

Inputs: `<ref.fa>`, `<manifest.tsv>` (columns `sample`, `tech`, `files`; FASTQ paths relative to the manifest), an
output path and a thread count.

| Stage | Work | Source |
| --- | --- | --- |
| Build | compile a generic and, if the compiler can, an AVX2 binary into `bin/` | `build.sh` |
| Start | build if needed, choose the binary by CPU features | `run.sh` |
| Control | read the manifest, pick seed sizes, run the stages below | `src/main.cpp` |
| Reference | parallel FASTA parsing, one byte per base, padding between contigs | `src/reference.cpp`, `src/reference.h` |
| Index | parallel syncmer scan, partitioning, bucket sort | `src/index.cpp`, `src/index.h` |
| Reads | own gzip/DEFLATE decoder [12], FASTQ batches, one reader thread per file | `src/inflate.cpp`, `src/inflate.h`, `src/fastq.cpp`, `src/fastq.h` |
| Illumina, pass 1 | pilot, candidates, verification, pairing, deferral | `src/short_mapper.cpp`, `src/short_mapper.h`, `src/align.h` |
| Illumina, pass 2 | donor alleles; rounds and block moves | `src/donor.cpp`, `src/donor.h`, `src/refine.cpp`, `src/refine.h` |
| ONT, HiFi | anchors, chains, gap filling, extension | `src/long_mapper.cpp`, `src/long_mapper.h`, `src/path_aligner.cpp`, `src/path_aligner.h` |
| Output | SAM text written in order by all workers | `src/output.cpp`, `src/output.h` |
| Shared | base codes, thread team, buffers | `src/common.h` |

Data flow: reference -> index; FASTQ -> batches -> pilot -> pass 1 -> SAM records of settled pairs, plus deferred
pairs and evidence -> pass 2 -> SAM records of deferred pairs. Long reads go from batches straight to SAM.

Output: one SAM file with header, one record per read, mate fields and flags for pairs, and `NM` and `AS` tags.
Deferred pairs follow all other pairs. Setting the environment variable `SISKIN_VERBOSE` prints stage times to stderr
and does not change the output.

## References

These works are the background of the methods. They were cited from memory: network access was not used during
development, so bibliographic details were not checked again. No program or source code was consulted or copied.

1. Edgar R. Syncmers are more sensitive than minimizers for selecting conserved k-mers in biological sequences. PeerJ 9:e10805, 2021.
2. Bentley J. Programming pearls: algorithm design techniques. Communications of the ACM 27(9), 1984 (Kadane's scan).
3. Smith TF, Waterman MS. Identification of common molecular subsequences. J Mol Biol 147:195-197, 1981.
4. Gotoh O. An improved algorithm for matching biological sequences. J Mol Biol 162:705-708, 1982.
5. Wozniak A. Using video-oriented instructions to speed up sequence comparison. CABIOS 13:145-150, 1997.
6. Li H, Ruan J, Durbin R. Mapping short DNA sequencing reads and calling variants using mapping quality scores. Genome Research 18:1851-1858, 2008.
7. Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997, 2013 (mate rescue, end bonus).
8. Dempster AP, Laird NM, Rubin DB. Maximum likelihood from incomplete data via the EM algorithm. J R Stat Soc B 39:1-38, 1977.
9. Ji Y et al. BM-Map: Bayesian mapping of multireads for next-generation sequencing data. Biometrics 67:1215-1224, 2011.
10. Prodanov T, Bansal V. Sensitive alignment using paralogous sequence variants improves long-read mapping and variant calling in segmental duplications. Nucleic Acids Research 48:e114, 2020.
11. Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 34:3094-3100, 2018 (anchor chaining).
12. Deutsch P. RFC 1951 (DEFLATE) and RFC 1952 (gzip), 1996.

## Development results

### Data and how to read the numbers

The only data used was the supplied `dev/mini` set: a 12.16 Mb yeast reference with 17 contigs and 300,000 pairs of
100-base Illumina reads. Thresholds were chosen by hand on this same set, so **all scores below are development scores
and probably optimistic**. The subsets are parts of the same reads, not independent data.

Machine: AMD EPYC 7543, 8 threads allowed, GCC 15.3.0. The host was shared (load average 60-70 from other work) and
its speed drifted by about 20 % during the session: one binary took 4.4 s and later 5.2 s for the same run. Timings
are therefore only comparable within one table.

### Commands

Run from a working directory that holds a copy of the tool as `mapper/`, with `dev/mini` and the supplied `score.py`
one level up:

    sh mapper/build.sh
    mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
    python -c 'import sys; sys.path.insert(0, ".."); import score; print(score.score_run("../dev/mini", "out.sam", "../dev/mini", 0))'

### Accuracy, full mini set (supplied scorer)

| F1 | F1 at MAPQ >= 20 | AP | mapped | CIGARs replayed | failure |
| --- | --- | --- | --- | --- | --- |
| 0.99984 | 0.99970 | 0.99980 | 100 % | 1,000 | none |

96 of 600,000 reads were placed wrongly. By MAPQ (reads / wrong): 1-9: 115 / 35; 10-19: 148 / 11; 20-39: 1,815 / 5;
40-59: 30,223 / 25; 60: 567,699 / 20.

### Runtime, full mini set

| Binary | Threads | Runs | Wall s | CPU s (user + system) | Peak memory |
| --- | --- | --- | --- | --- | --- |
| AVX2 | 8 | 5 | 1.10-1.19 | 5.30-5.43 | 286-294 MB |
| AVX2 | 4 | 1 | 1.44 | 4.96 | 306 MB |
| AVX2 | 1 | 3 | 4.66-4.74 | 4.94-5.02 | 287-288 MB |
| generic | 8 | 1 | 3.22 | 22.0 | not recorded |

Times include index construction and output, measured with `/usr/bin/time` around `run.sh` after the build and with no
existing output file. The build itself took 23 s of wall time (40 CPU s). Outputs with 1, 4 and 8 threads and from the
generic binary were byte-identical.

### Contribution of each part (1 thread, one run each)

| Version | Wrong reads | F1 | CPU s |
| --- | --- | --- | --- |
| first pass only (nothing deferred) | 17,313 | 0.97115 | 3.64 |
| with donor-aware rounds | 924 | 0.99846 | 4.77 |
| with block moves (the tool) | 96 | 0.99984 | 5.04 |

### Other seed settings (2 threads, one run each)

These runs show how much the result depends on the seeds. Each used a throwaway build with only k and s changed; four
ran at the same time, so CPU times are approximate.

| k, s | Wrong reads | F1 | CPU s |
| --- | --- | --- | --- |
| 15, 13 | 80 | 0.99987 | 5.7 |
| **17, 15** | **96** | **0.99984** | 5.0 (1 thread) |
| 17, 13 | 210 | 0.99965 | 6.3 |
| 19, 17 | 191 | 0.99968 | 8.0 |
| 19, 15 | 308 | 0.99946 | 6.9 |
| 21, 17 | 564 | 0.99891 | 18.8 |

### Lower coverage

Subsets are consecutive pairs of the mini set. They were scored with a small helper that applies the supplied scorer's
rules and agreed with it on the full set.

| Pairs | Coverage | Wrong reads | F1 | F1 at MAPQ >= 20 |
| --- | --- | --- | --- | --- |
| 1-150,000 | 2.5x | 2,619 of 300,000 | 0.99127 | 0.99353 |
| 150,001-300,000 | 2.5x | 2,012 of 300,000 | 0.99329 | 0.99462 |
| 1-30,000 | 0.5x | 1,464 of 60,000 | 0.97560 | 0.98049 |

The donor-aware pass needs coverage. At 0.5x it adds little.

### Long-read code on supplied short reads

No ONT or HiFi reads were supplied and none were generated. The long-read code was only run on the 300,000 mate-1
Illumina reads (100 bases), declared as `ont` or `hifi`. This exercises seeding, chaining, end extension and output.
**It is not a measurement of long-read accuracy or speed.**

| Mode, mate-1 reads | F1 | F1 at MAPQ >= 20 | AP | mapped |
| --- | --- | --- | --- | --- |
| `ont` | 0.96055 | 0.96841 | 0.95950 | 99.92 % |
| `hifi` | 0.95250 | 0.93511 | 0.94322 | 98.22 % |
| `illumina`, single-end | 0.96185 | 0.97244 | 0.96097 | 99.88 % |

The supplied scorer replayed 1,000 CIGARs in each case without failure. Outputs with 1 and 8 threads were identical.

### Other checks

- *Every record.* A separate script checked all 1.5 million records of the four outputs above: CIGAR against SEQ
  length, contig bounds, `NM`, mate flags, mate positions, template lengths, duplicates, and SEQ and QUAL against the
  input. It found no problem.
- *Long-read kernel.* The banded aligner was compared with a plain quadratic implementation. 30,000 alignments of
  supplied reads to their loci were all valid and optimal. 180 alignments between pieces of reference repeats, 50 to
  7,000 bases long, were all valid; 61 scored below the unbanded optimum because the band is limited.
- *Small inputs.* One pair, 1,000 pairs, empty FASTQ files and a manifest with rows of all three technologies ran
  without error on 1 and 16 threads with identical output. Mate files of different length and a missing file stop the
  run with an error message and a nonzero exit code.

### Problems found and fixed

- The first donor model knew only reference/alternative genotypes. The data has many sites with two different
  non-reference alleles; ten genotypes cut wrong reads from about 4,800 to about 930.
- As a diagnosis, one throwaway build started the second pass from the development truth. It ended with 114-117 wrong
  reads, so the remaining errors were failures of the search, not of the model. Block moves were added for this
  reason. That build and the truth are not part of the tool.
- Early block moves crossed contig ends, and credited themselves with gains from pending updates. Moves now stay
  inside one contig and start from a settled state.
- The long-read kernel overflowed 16-bit scores in 15 of 150 repeat alignments. Its constants were changed.
- Review of the long-read code found chains that crossed contigs (such reads were lost), extension that stopped inside
  a read at a block seam, and unaligned comparison of long gaps. After these fixes the `ont` run above rose from F1
  0.9554 to 0.9606 and the `hifi` run from 0.9442 to 0.9525; the kernel fix also falls between these measurements.

### Not measured

- Accuracy and speed on real ONT or HiFi reads: no such data was supplied.
- Genomes larger than 12 Mb: no such data was supplied. Seed sizes above 200 Mb, memory use and run time at that scale
  are design choices, not results.
- Illumina read lengths other than 100 bases, coverage above 5x, and reads with ambiguous bases, for the same reason.
- Comparison with other mappers: none was run.
- GPU execution: not implemented.

## Limits

- *Profiles.* `illumina`, `ont` and `hifi` are declared separately, all for CPU and DNA. A manifest may have rows of
  different technologies, but each row is mapped on its own and no information is combined.
- *Long reads* are supported by design but untested on real data (see above). Each read gets one primary record; there
  are no supplementary or secondary records, so split reads show only their best part. The donor-aware pass is not
  used for them.
- *Libraries.* Pairs are expected to face each other. Mate-pair and RNA libraries are not supported.
- *Donor model.* It assumes a diploid sample. For haploid samples heterozygous rates should fit to low values. Pools
  and higher ploidy violate the model.
- *Coverage.* Reads in identical repeats can only be resolved when other reads show differences between the copies.
- *Single-end Illumina* works, but uses default error costs and no second pass.
- *Reference.* At most about 4.29 billion bases including padding.
- *Read length.* Illumina reads longer than 4,000 bases are left unmapped.
- *Memory.* Expect about 1 byte per base for the reference and 8 bytes per seed for the index, plus an offset table.
  Deferred pairs may take 6 GB; when the allowance is used up, further ambiguous pairs keep their first-pass result.
- *Input checks.* The gzip decoder checks lengths but not CRC sums. Mate files must list pairs in the same order; names
  are not compared.
- *Speed without AVX2.* The generic binary gives the same output but used about four times the CPU time.
