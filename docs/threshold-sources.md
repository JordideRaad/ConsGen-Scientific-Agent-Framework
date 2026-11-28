# Threshold sources: verification of 2026-11-23

The spec's threshold table (`specs/slice1-genomics-qc.md`, Thresholds) first gave its
sources from memory (ASSUMPTION, director, spec review 2026-11-20). On 2026-11-23 each source
was read and checked for the value it recommends. Quotes are from the copies listed at the
end. The director's decisions on the findings (2026-11-23) are recorded in the spec and in
`docs/decisions.md`.

| ID | Value | What the source says | Outcome |
|---|---|---|---|
| T1 | DP < 5 masked | O'Leary et al. 2018: worked examples code genotypes with "<5 reads as missing" (red snapper, southern flounder) or "<3 reads" (red drum); thresholds should be set from "frequency distributions of parameters including missing data per locus and individuals, read depth, and heterozygosity" | Supports the practice, not one value: ASSUMPTION for 5 |
| T2 | > 2 × median of mean site depth | O'Leary et al. 2018: "Loci with excess coverage are best identified by generating a frequency distribution of coverage and choosing thresholds, for example, two times the mode (Willis et al. 2017) or the 90th quantile" | Source uses the mode; the median is kept (DECISION, director, 2026-11-23): ASSUMPTION |
| T3 | site call rate ≥ 0.90 | PLINK 2 `--help geno`: "Exclude variants (--geno) ... with missing call frequencies greater than a threshold (default 0.1)", applied only when `--geno` is given without a value. Chaille et al. 2024: "loci shared by at least 90% of the population retained" (r = 0.90), a per-population locus filter, not a per-site call rate | PLINK 2 default supports 0.90; Chaille uses a related but different filter |
| T4 | MAF ≥ 0.02 | Chaille et al. 2024: "SNPs were further filtered for a minor allele frequency (MAF) cutoff of 0.02" | Supported |
| T5 | heterozygote excess p < 0.001 | O'Leary et al. 2018: "Multi-locus contigs can be identified by assessing distributions of read depth, excess heterozygosity, and the number of haplotypes"; McKinney et al. 2017: paralogs show an excess of heterozygotes and skewed read ratios. No p-value is given | Supports the practice: ASSUMPTION for the p-value |
| T7 | sample missingness > 0.20 | Anderson et al. 2010: "Typically, individuals with more than 3–7% missing genotypes are removed"; they chose "a genotype failure rate ≥0.03". Marees et al. 2018: "first filter SNPs and individuals based on a relaxed threshold (0.2; >20%) ... Then a filter with a more stringent threshold can be applied (0.02)". O'Leary et al. 2018 (RAD data): example filter sets allow 25% to 70% missing data per individual | Anderson does not support 0.20 (GWAS arrays). Basis is Marees' relaxed pass and O'Leary's RAD examples (DECISION, director, 2026-11-23): PARAMETER |
| T8 | median ± 3 × scaled MAD | Anderson et al. 2010: exclude "a heterozygosity rate ± 3 s.d." from the mean; Marees et al. 2018: "removing individuals who deviate ±3 SD from the samples' heterozygosity rate mean". Leys et al. 2013: "b = 1.4826, a constant linked to the assumption of normality"; "By default, we suggest a threshold of 2.5"; Miller (1991) "proposes the values of 3 (very conservative), 2.5 (moderately conservative) or even 2 (poorly conservative)" | ± 3 and 1.4826 supported; 3 is the "very conservative" choice, 2.5 Leys' default: ASSUMPTION for 3 |
| T9 | KING 0.354 / 0.177 / 0.0884 / 0.0442 | KING manual (--kinship): "an estimated kinship coefficient range >0.354, [0.177, 0.354], [0.0884, 0.177] and [0.0442, 0.0884] corresponds to duplicate/MZ twin, 1st-degree, 2nd-degree, and 3rd-degree relationships respectively" | Supported (STANDARD). Checked against the KING manual; the paper's Table 1 could not be read |

T6, T10, T11, T12 and T13 cite no source (ASSUMPTION or PARAMETER in the spec), so there was
nothing to verify.

## References and the copies read

- O'Leary SJ, Puritz JB, Willis SC, Hollenbeck CM, Portnoy DS (2018). These aren't the loci
  you're looking for: principles of effective SNP filtering for molecular ecologists.
  Mol Ecol 27(16):3193–3206. doi:10.1111/mec.14792. Accepted manuscript:
  https://repository.library.noaa.gov/view/noaa/63502
- Chaille et al. (2024). J Hered 115(1):19–31. doi:10.1093/jhered/esad069.
  https://academic.oup.com/jhered/article/115/1/19/7339566
- McKinney GJ, Waples RK, Seeb LW, Seeb JE (2017). Mol Ecol Resour 17(4):656–669.
  doi:10.1111/1755-0998.12613 (abstract-level check only)
- Anderson CA et al. (2010). Data quality control in genetic case-control association
  studies. Nat Protoc 5(9):1564–1573. doi:10.1038/nprot.2010.116. Copy read: University of
  Helsinki course page (wiki.helsinki.fi)
- Marees AT et al. (2018). Int J Methods Psychiatr Res 27(2):e1608. doi:10.1002/mpr.1608.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC6001694
- Leys C, Ley C, Klein O, Bernard P, Licata L (2013). Detecting outliers. J Exp Soc Psychol
  49(4):764–766. doi:10.1016/j.jesp.2013.03.013. Copy read:
  https://dipot.ulb.ac.be/dspace/bitstream/2013/139499/1/Leys_MAD_final-libre.pdf
- Manichaikul A et al. (2010). Bioinformatics 26(22):2867–2873. KING manual:
  https://www.kingrelatedness.com/manual.shtml
- PLINK v2.0.0-b.1.4 (7 Nov 2026), `plink2 --help geno`

## T18 (ticket 24)

T18, k of the relative rule for the extreme kinship pattern, cites no source: it is a
PARAMETER for measurement (DECISION, director, 2026-11-24). The form, the median plus or minus
k scaled MADs (MAD x 1.4826), is the robust outlier rule that T8 already uses for F_HOM.

## T19 (ticket 30)

T19, the concordance an undeclared duplicate-level pair needs to count as a duplicate, is a
PARAMETER (DECISION, director, 2026-11-28). It was first set to 0.98; the eval tests then
showed that simulated true duplicates fall below it, so it is 0.95 (equal to T10) for now.
Basis: measured concordance: declared replicates in the full-size simulation (seed 27) 0.981–0.983, planted undeclared duplicates in the mini eval 0.971 and 0.984; Baer's Pochard 185–199 0.953 (0.961 at DP ≥ 20), 053 with 187/188/190 0.83–0.85. No replicate benchmark exists for real ddRAD data from this study. Baer's Pochard 185–199 is borderline (just above 0.95) and cannot be resolved
without a replicate benchmark or the studbook. **Open:** no published benchmark for replicate
concordance in RAD/ddRAD data has been read yet (backlog). To be included in the sensitivity
analysis.

The Baer's Pochard values above are unresolved QC observations, not findings about individual
birds, the study or its pedigree.
