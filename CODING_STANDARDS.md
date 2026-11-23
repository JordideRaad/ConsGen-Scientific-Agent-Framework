# Coding standards (for reviewers)

Read by the reviewers (`mp-code-review` standards and spec axes, `code-review`), not by the
implementer. These are the judgement calls that reviews of Slice 1 kept finding after the
code was written. Mechanical rules are tests, not entries here: ruff, the hooks, and
`tests/test_repo_rules.py` (LF output, ticket status values).

The rules in `CLAUDE.md` still apply; this file adds what to look for in a diff.

1. **Every analytical choice is labelled.** A threshold, filter, scoring rule or method in
   code comments, specs, reports or docs carries DECISION (with where it was decided),
   STANDARD (with a source), ASSUMPTION or PARAMETER. Flag a choice with no label, or a
   label that does not fit (a STANDARD without a source; a DECISION nobody made).

2. **A decision changes the spec and the ticket in the same change.** When the code follows
   a new director decision, the spec, the ticket and the glossary say so too. Flag a diff
   where the code and its spec disagree.

3. **Nothing disappears silently.** NaN, a zero spread, an empty group, too few sites, a
   skipped check: each is reported as such, never shown as a normal value ("unrelated",
   "assessed", 0). Flag any path where an input that cannot be assessed looks like a result.

4. **Docstrings give the biological meaning.** Public functions say what their inputs and
   outputs mean biologically (which samples, which sites, which measure from the glossary),
   not only their types.

5. **Numbers in docs are copied, never worked out.** A rate, count or total in a README,
   report or note comes from a results file or a tool's output and cites it. A total added up
   by hand, or two rows merged into one rate, breaks CLAUDE.md rule 1.

6. **Deletion guards the path actually deleted.** Any `rmtree`, `unlink` or overwrite
   checks the final path that is removed, not the config value it was built from. Paths are
   compared ignoring case (Windows), and nothing under `data/raw/` can ever be removed
   (CLAUDE.md rule 7). Flag a deletion whose guard can be bypassed by a name or a setting.

7. **Changes the director approves are flagged.** An edit to `CLAUDE.md`, a spec, a
   threshold, a method, or `CODING_STANDARDS.md` itself is listed in the review as needing
   the director's approval (CLAUDE.md rule 12), even when it looks small.
