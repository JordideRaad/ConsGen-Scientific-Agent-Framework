# Scientific review: <report name>

- **Report:** `<path>`
- **Level:** 1 Report / 2 Traced / 3 Independent
- **Reviewed:** <date> · **Evidence used:** <files and tools>
- **Not available:** <inputs or tools missing, and the checks this disabled>

## Verdict

| Area | Verdict | Findings that block use |
|---|---|---|
| A. Computational | pass / concern / fail | <IDs or none> |
| B. Data integrity | | |
| C. Statistical | | |
| D. Biological plausibility | | |

One paragraph: can the report be used as it is, and if not, what has to change first.

## Findings

One block per finding, most severe first.

### <ID> <short title> — <fail / concern> · <blocks use / fix before next run / note>
- **Observed:** what the report or data show.
- **Trace:** file and value (e.g. `_work/king.kin0`, 4875a–4875b, KING 0.499).
- **Why it matters:** the effect on results or interpretation.
- **Explanations:** technical vs biological, where relevant.
- **Recommended:** the fix or the test that resolves it. A recommendation only; the director decides.

## Checks

| ID | Verdict | Evidence or reason |
|---|---|---|
| A1 | | |
| … | | |

Every check in `checklist.md` appears here, including those **not run** (with the level or tool that would run them).

## For the director

- Decisions needed: <list>
- Suggested reruns or sensitivity checks: <list>
