# 0001. QC tooling on Windows: native PLINK 2 plus pure Python

- Status: accepted
- Date: 2026-11-20
- Decided by: the director (grill-with-docs on Slice 1, round 1, Q2)

## Context

Slice 1 needs sample- and variant-level QC on diploid SNP VCFs. The director works on
Windows 11. On 2026-11-20 the machine had no WSL, conda, Docker, PLINK or bcftools;
Python 3.13 and R 4.6.2 were available. CLAUDE.md rule 1 prefers established tools for
kinship, heterozygosity and allele-frequency calculations.

Facts checked on 2026-11-20:
- PLINK 2 has an official native Windows 64-bit build (Beta 1.4, build 20261107),
  https://www.cog-genomics.org/plink/2.0/. It supports `--missing`, `--het`, `--hardy`,
  `--freq`, `--make-king(-table)` (KING-robust), `--geno`, `--mind`, `--maf`, `--hwe`,
  `--vcf-min-dp` and `--vcf-min-gq`.
- bcftools has no native Windows build.
- htslib-based Python readers (cyvcf2, pysam) have no Windows wheels for Python 3.13.
  scikit-allel (1.3.13) and vcfpy (0.14.2) do, as do msprime (1.4.5) and tskit (1.0.4).

## Decision

Use the native Windows PLINK 2 binary for missingness, heterozygosity, HWE, allele
frequencies and KING-robust kinship. Use Python for VCF parsing, depth statistics,
replicate concordance and sample-sheet validation. Do not use bcftools in Slice 1.

## Alternatives considered

- WSL2 with PLINK 2 and bcftools: the standard Linux route, but needs admin rights, a
  restart and a second environment to maintain.
- Docker or conda: not installed; same set-up cost as WSL.
- Pure Python only, including our own heterozygosity and kinship code: conflicts with
  rule 1, or needs extra validation against an established tool.

## Consequences

- PLINK 2 is a beta release: record the exact build string in every provenance record.
- PLINK 2 `--het` needs reliable allele frequencies; with small sampling groups, the
  frequencies should be computed once (`--freq`) and passed in (`--read-freq`).
  `--hardy`, `--hwe`, `--freq` and `--maf` use founders only when pedigree information is
  present. Both points become PARAMETER or DECISION items in the Slice 1 spec.
- How `--vcf-min-dp` treats a missing DP field is undocumented; a test must establish it.
- If a later slice needs bcftools, revisit with WSL.
- The choice of Python VCF reader (own parser, scikit-allel or vcfpy) is open.
