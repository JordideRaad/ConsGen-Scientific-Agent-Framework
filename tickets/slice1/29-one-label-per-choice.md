# 29: One label per line in the report's analytical choices

**What to build:** split each compound line in the report's section "Analytical choices"
into lines that carry one label each, so that, for example, "DECISION: the PCA is
descriptive" and "PARAMETER: LD-pruning window and r² threshold" are separate lines. Then
`report_summary` (ticket 27) can filter open items by the leading label alone. Requested by
the director on 2026-11-28, in the ticket 27 review; kept out of ticket 27 so it does not
widen it.

**Blocked by:** 27

**Status:** ready-for-agent

- [ ] every line in section "Analytical choices" starts with exactly one of DECISION,
  STANDARD, ASSUMPTION or PARAMETER and carries no other label
- [ ] the open items in the summary file are then the lines whose leading label is
  ASSUMPTION or PARAMETER; the director confirms the switch from the broad rule of ticket 27
- [ ] test: no line in section "Analytical choices" of a test report carries two labels
