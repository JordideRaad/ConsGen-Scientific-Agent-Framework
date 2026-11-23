# 18: PDF report

**What to build:** every `sciagent qc` run also writes a ready-made PDF report with all
filters, statistics, figures and the approval section, made from the same content as the
Markdown report. Spec: Slice 1 extension, PDF report (DECISION, director, 2026-11-23).

**Blocked by:** 17

**Status:** done (approved by the director, 2026-11-23)

- [x] fpdf2 added as a dependency (approved by the director, 2026-11-23), its version in the
  provenance
- [x] The PDF is built from the same report content as the Markdown (one source), in the same
  sections and order; a test checks that every section heading and every flag in the
  Markdown also appears in the PDF text
- [x] A4 portrait; every table in full, with page breaks inside long tables; figures at page
  width; the approval section last, on its own
- [x] Both report files are in the provenance record with checksums
- [x] Off in the eval and the sensitivity analysis (internal option); a test checks that
  `sciagent qc` writes it
- [x] Planted-error test: a report with a flag that is not rendered (for example a dropped
  table row) is caught by the section and flag check
- [x] The README's Getting started mentions the PDF

Decided by the director after the review (2026-11-23): (1) a failed PDF leaves the Markdown
report and its provenance, with the reason; (2) pypdf as a test-only dependency; (3) pypdf
in the CLAUDE.md install line.
