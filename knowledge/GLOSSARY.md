# Glossary

Canonical terms for this project. Use them exactly as defined here (CLAUDE.md, rule 3).
Only the director adds or changes entries; Claude proposes them.

Entry format:

```markdown
### Term
**Definition:** one or two sentences.
**Not to be confused with:** related terms and how they differ.
**Source:** reference, or "DECISION (director, date)".
```

## Terms

### Individual
**Definition:** One organism.
**Not to be confused with:** Sample (a sequenced library from an individual; one individual can have several samples).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Sample
**Definition:** One sequenced DNA library, corresponding to one genotype column in the VCF. Every sample belongs to exactly one individual.
**Not to be confused with:** Individual (the organism the sample comes from).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Replicate
**Definition:** A sample that the sample sheet declares to come from the same individual as another sample. Its genotypes are expected to match closely. A replicate is a declaration, not a finding.
**Not to be confused with:** Duplicate (a close genotype match that the sample sheet does not declare).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Duplicate
**Definition:** Two samples whose genotypes match closely although the sample sheet does not declare them as coming from the same individual. Always a finding: a data-integrity problem such as a sample swap or one individual entered twice.
**Not to be confused with:** Replicate (a declared same-individual pair).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Replicate discordance
**Definition:** Two samples declared as replicates whose genotypes do not match closely. Always a finding; likely causes include a sample swap or contamination.
**Not to be confused with:** Duplicate (an undeclared match, the opposite situation).
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).

### Sampling group
**Definition:** The label in the sample sheet that groups samples by where or how they were collected (for example a locality, a captive facility or a wild site). A descriptive label, not a genetic claim. HWE tests and heterozygosity outlier checks are done within each sampling group.
**Not to be confused with:** Biological population (a group of interbreeding individuals) and management population (a group managed as one unit); a sampling group can coincide with either, but is not assumed to.
**Source:** DECISION (director, 2026-11-20, grill-with-docs on Slice 1).
