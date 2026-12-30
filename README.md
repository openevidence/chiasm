# CHIASM

CHIASM is a single, zero-tuning C++20 variant caller that calls SNPs, indels, and structural variants across Illumina, PacBio HiFi, and Oxford Nanopore reads—for one sample, several sequencing platforms combined, or a Mendelian family—without pretrained neural weights or platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

## Install

Prebuilt Linux and macOS wheels statically bundle `htslib`, so no compiler is required on supported platforms:

```bash
pip install chiasm
chiasm call -b sample.bam -f reference.fa -o calls.vcf -t 16
```

## Quick start

```python
import chiasm

# Unified germline small-variant (<50 bp) and structural-variant (>=50 bp) calling
chiasm.call_variants("wgs.bam", "reference.fa", "calls.vcf", threads=16)

# Targeted exomes or capture panels (small variants only)
chiasm.call_variants("exome.bam", "reference.fa", "small.vcf", threads=16, small_only=True)

# Combine multiple platforms in one shared haplotype graph (put long reads first for SVs)
chiasm.call_variants(["hifi.bam", "illumina.bam"], "reference.fa", "joint.vcf", threads=16)

# Joint Mendelian family calling
chiasm.call_trio_joint(
    ref_path="reference.fa",
    proband_bam="child.bam",
    out_vcf="trio.vcf.gz",
    maternal_bam="mother.bam",
    paternal_bam="father.bam",
    threads=16,
)

# Bounded-memory streaming alignment (FASTQ / FASTA / uBAM -> sorted, indexed BAM)
chiasm.align_to_bam("reference.fa", "reads.fq.gz", "sample.bam", sample_name="PROBAND", threads=16)
```

## Why CHIASM

- **One caller across every major sequencing platform:** Replaces multi-tool pipelines (`Clair3`, `GATK HaplotypeCaller`, `bcftools`, `FreeBayes`, `Manta`, `Sniffles2`, `cuteSV`) with one native CPU engine that learns sequencing error rates, repeat slippage, allele balance, and copy number directly from each BAM or CRAM file.
- **High accuracy on both small and structural variants:** Leads 32 of 33 comparisons across 18 open GIAB benchmarks against the callers above, averaging **0.9858** SNP F1, **0.9564** indel F1, and **0.8254** structural-variant F1 (up to **0.9503** on Nanopore structural variants and **0.9460** on PacBio HiFi).
- **Native multi-machine and family calling:** Combines reads from distinct sequencing platforms with zero input-order drift, and phases probands with parents under exact Mendelian priors across differing contig headers.
- **Strict negative-control and symmetry calibration:** Produces zero false calls across pure-reference, depth-gradient, PCR-jackpot, strand/read-end, bimodal paired-end, and structureless controls, and zero changed SNP calls when reversing every read across all 64 Mb of human chromosome 20.

## Benchmarks

![CHIASM benchmark accuracy across 18 open GIAB datasets, whole-genome structural variants, older Nanopore reads, multi-machine calling, and family parent-swap controls](figures/fig1_giab_unified_benchmark.png)

*Figure 1: Small-variant (A) and structural-variant (B) accuracy across 18 open GIAB datasets against the best tested caller (`Clair3`, `GATK HaplotypeCaller`, `bcftools`, `FreeBayes`, `Manta`, `Sniffles2`, `cuteSV`), plus whole-genome Illumina structural variants (C), legacy ONT R9.4.1 reads (D), joint Illumina + HiFi calling (E), and family parent-swap symmetry (F). Full per-dataset scores are shown in the figure.*

| Suite | CHIASM Mean F1 | Best Tested Caller |
|---|---:|---:|
| Small-variant SNPs (15 open GIAB sets) | **0.9858** | 0.9762 |
| Small-variant indels (15 open GIAB sets) | **0.9564** | 0.9294 |
| Structural variants (3 GIAB chr21 sets) | **0.8254** | 0.6015 |

Reproduce GIAB accuracy and homopolymer stratifications directly from public NIST URLs in one command using [`benchmarks/reproduce_public.py`](benchmarks/reproduce_public.py):

```bash
python3 benchmarks/reproduce_public.py --region chr20:10000000-11000000 --platforms illumina,hifi
```

## Negative controls and invariance

![CHIASM simulated hard cases, whole-chromosome reverse-complement symmetry, five classes of negative controls, trio controls, and copy-number checks](figures/fig2_paradigm_ablation_and_adversarial.png)

*Figure 2: Simulated hard cases including homozygous-skewed contigs, de novo trio mutations, focal four-copy gains, and bimodal paired-end artifacts (A); whole-chromosome reverse-complement invariance across 64 Mb of human chr20 (B); five negative-control classes and determinism checks (C); Mendelian violation rates on related vs unrelated trios (D); and copy-number accuracy on chrX, chrY, chrM, and exomes (E).*

CHIASM stays quiet when no true variant is present and gives the same SNP calls when reads are reversed, renamed, shuffled, or recompressed. One known edge case remains in a low-depth pure-reference unit control (1 false call in 500 kb at 5× depth), and Clair3 scores marginally higher on HG004 chr20 HiFi SNPs (0.9990 vs 0.9989) and legacy ONT R9.4.1 SNPs.

## How it works

![CHIASM unified architecture, peak memory, CPU time, and wall-clock scaling across 22 datasets](figures/fig3_architecture_and_scaling.png)

*Figure 3: End-to-end calling architecture (A), matched 6-thread CPU time and peak memory across 22 runs (B), and run-order-controlled wall-clock scaling (C).*

For every input file, CHIASM places each contig in a canonical physical orientation, then fits context-specific base and indel error laws, repeat-slippage distributions, allele balance, and within-contig integer copy number directly from the alignments. Small variants (< 50 bp) are called by local haplotype assembly under those learned error laws, while structural variants (≥ 50 bp) are assembled from continuous long-read tracts and paired-end donor bridges and merged cleanly at 50 bp into one deterministic VCF stream.

## Limitations and trade-offs

- **Benchmark comparator scope:** Figure 1 compares against `Clair3`, `GATK HaplotypeCaller`, `bcftools`, `FreeBayes`, `Manta`, `Sniffles2`, and `cuteSV`; it does not include `DeepVariant`, `pbsv`, or `sawfish`. On an unseen benchmark suite against `DeepVariant`, Illumina SNP accuracy is level.
- **Structural-variant runtime and memory:** On structural variants, CHIASM is 4×–6× slower and uses substantially more RAM than `Sniffles2`, trading runtime and memory for roughly +16 points of SV F1.
- **Long Nanopore homopolymers and haploid overrides:** ONT R10.4.1 homopolymers of 12 bp or longer remain the primary indel error mode (0.55–0.64 F1), and standalone mitochondrial (`chrM`) or haploid microbial genomes do not yet have a `--ploidy` override.
- **Multi-machine SV input order and documentation:** In multi-machine `chiasm call`, all files inform small variants while SV assembly scans the first file (put the long-read BAM first); split-read SVs extend up to 50 Mb. An updated manuscript is in preparation; fixed constants live in [`docs/constants.md`](docs/constants.md) and version history in [`CHANGELOG.md`](CHANGELOG.md).

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander and {OpenEvidence}},
  title   = {CHIASM: Zero-Tuning Unified Germline, Structural, and Mendelian Trio Variant Calling},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm},
  note    = {Corresponding author: OpenEvidence}
}
```

See also [`CITATION.cff`](CITATION.cff) and [`LICENSE`](LICENSE) (MIT License, Copyright (c) 2026 Alexander Tarashansky, OpenEvidence).
