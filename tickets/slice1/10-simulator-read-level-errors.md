# 10: Simulator: read-level planted errors

**What to build:** contamination and a batch of collapsed paralog sites can be switched on,
and the truth file records the affected samples or sites and the strength.

**Blocked by:** 08

**Status:** done (approved by the director, 2026-11-22)

- [ ] Contamination: reads of one sample mixed with reads of another at 10% and 30%
- [ ] Paralog batch: a set of sites where two loci are collapsed into one, giving excess heterozygotes and raised depth
- [ ] Each is switchable on its own in the config
- [ ] Tests: a contaminated sample has raised heterozygosity compared to its clean version; planted paralog sites have raised depth and heterozygote excess; the truth file lists them
