"""Ticket 26: the PCA's "samples between groups" list, measured on the swaps in the eval.

DECISION (director, 2026-11-25): a case may set `pca = true`; both swap cases (between groups,
and within a group as the control) run with the PCA on, and so do the clean datasets, as a
background rate. The list is a separate, descriptive table, not a swap check: it never changes
a catch rate.
"""

import pytest
from test_eval import eval_config

from sciagent import evaluate
from sciagent.errors import QcInputError
from sciagent.evaluate import dataset_tasks, load_eval_config, run_eval

BETWEEN = '[[case]]\nname = "swap between groups"\nplanted = { swap_between_groups = true }\n'


def with_pca(case: str, value: str = "true") -> str:
    return case + f"pca = {value}\n"


def test_a_case_can_switch_the_pca_on_and_the_clean_datasets_follow(tmp_path):
    duplicate = '[[case]]\nname = "duplicate"\nplanted = { undeclared_duplicate = true }\n'
    config = load_eval_config(eval_config(tmp_path, cases=[with_pca(BETWEEN), duplicate]))

    tasks = dataset_tasks(config, tmp_path / "work")

    pca_by_case = {(t["case"], t["seed"]): t["pca"] for t in tasks}
    assert pca_by_case[("swap between groups", 1)] is True
    assert pca_by_case[("duplicate", 1)] is False
    assert pca_by_case[(None, 1)] is True  # clean: on because a case asks for the PCA


def test_without_a_pca_case_nothing_runs_the_pca(tmp_path):
    config = load_eval_config(eval_config(tmp_path, cases=[BETWEEN]))

    assert not any(t["pca"] for t in dataset_tasks(config, tmp_path / "work"))


def test_a_pca_setting_that_is_not_true_or_false_is_refused(tmp_path):
    with pytest.raises(QcInputError, match="pca must be true or false"):
        load_eval_config(eval_config(tmp_path, cases=[with_pca(BETWEEN, '"yes"')]))


def swap(samples, linked):
    return {
        "type": "swap between groups",
        "samples": samples,
        "linked_to_true_group": dict(zip(samples, linked, strict=True)),
    }


CASES = [{"name": n} for n in ("swap between groups", "swap within group", "duplicate")]


def outcome(case, planted, pca, flags=(), assessed=True):
    return {"case": case, "seed": 1, "planted": planted, "flags": list(flags),
            "samples": 40, "checks_assessed": assessed, "pca": pca}  # fmt: skip


def flag(check, *samples):
    return {"source": "pair", "kind": "needs review", "check": check, "samples": list(samples)}


@pytest.mark.xfail(strict=True, reason="ticket 26 review: not built yet")
def test_the_pca_listing_is_counted_per_swapped_sample_and_beside_the_swap_checks():
    # Known answer, hand-made outcomes. Seed 1: a (linked) caught by a swap check and listed;
    # b (unlinked) missed by the swap checks but listed. Seed 2: c (unlinked) missed and not
    # listed; d (unlinked) not in the PCA (left out, for example a replicate). Clean seed 1:
    # 2 of 40 samples listed, 38 compared.
    pca1 = {"status": "assessed", "compared": ["a", "b", "x"], "listed": ["a", "b"]}
    pca2 = {"status": "assessed", "compared": ["c", "y"], "listed": ["y"]}
    outcomes = [
        {
            "case": "swap between groups",
            "seed": 1,
            "planted": [swap(["a", "b"], [True, False])],
            "flags": [flag("relatives across sampling groups", "a", "z")],
            "samples": 40,
            "checks_assessed": True,
            "pca": pca1,
        },
        {
            "case": "swap between groups",
            "seed": 2,
            "planted": [swap(["c", "d"], [False, False])],
            "flags": [flag("extreme kinship pattern", "y")],
            "samples": 40,
            "checks_assessed": True,
            "pca": pca2,
        },
        {
            "case": None,
            "seed": 1,
            "planted": [],
            "flags": [],
            "samples": 40,
            "checks_assessed": True,
            "pca": {
                "status": "assessed",
                "compared": [f"s{k}" for k in range(38)],
                "listed": ["s1", "s2"],
            },
        },  # fmt: skip
        {
            "case": "duplicate",
            "seed": 1,
            "planted": [],
            "flags": [],
            "samples": 40,
            "checks_assessed": True,
            "pca": None,
        },
    ]

    rows = {r.name: r for r in evaluate.pca_listing(outcomes, CASES)}

    assert set(rows) == {
        "swap between groups (linked)",
        "swap between groups (unlinked)",
        "clean datasets",
    }
    linked, unlinked = rows["swap between groups (linked)"], rows["swap between groups (unlinked)"]
    assert (linked.samples, linked.listed, linked.not_listed, linked.not_in_pca) == (1, 1, 0, 0)
    assert (linked.missed_by_swap_checks, linked.missed_and_listed) == (0, 0)
    assert (unlinked.samples, unlinked.listed, unlinked.not_listed, unlinked.not_in_pca) == (
        3,
        1,
        1,
        1,
    )
    assert (unlinked.missed_by_swap_checks, unlinked.missed_and_listed) == (3, 1)
    clean = rows["clean datasets"]
    assert (clean.samples, clean.listed, clean.not_listed, clean.not_in_pca) == (40, 2, 36, 2)


@pytest.mark.xfail(strict=True, reason="ticket 26 review: not built yet")
def test_a_pca_that_was_not_assessed_puts_its_samples_not_in_the_pca():
    # Planted error: a PCA that could not run must not count its swapped samples as "not
    # listed" (that would read as the PCA having looked and found nothing).
    outcomes = [
        {
            "case": "swap within group",
            "seed": 1,
            "planted": [{**swap(["a", "b"], [False, True]), "type": "swap within group"}],
            "flags": [],
            "samples": 40,
            "checks_assessed": True,
            "pca": {"status": "not assessed: too few sites", "compared": [], "listed": []},
        }
    ]

    rows = {r.name: r for r in evaluate.pca_listing(outcomes, CASES)}

    assert set(rows) == {
        "swap within group (control, linked)",
        "swap within group (control, unlinked)",
    }
    assert all(r.not_in_pca == 1 and r.listed == r.not_listed == 0 for r in rows.values())


@pytest.mark.xfail(strict=True, reason="ticket 26 review: not built yet")
def test_swaps_whose_checks_could_not_run_are_not_counted_as_missed():
    # Planted error (bug review): with too few retained sites (T13) the swap checks never ran;
    # the catch-rate table scores these swaps 'not assessed', so the PCA table must too.
    pca = {"status": "assessed", "compared": ["a", "b"], "listed": ["a"]}
    planted = [swap(["a", "b"], [False, False])]
    outcomes = [outcome("swap between groups", planted, pca, assessed=False)]

    (row,) = evaluate.pca_listing(outcomes, CASES)

    assert (row.missed_by_swap_checks, row.missed_and_listed) == (0, 0)
    assert row.swap_checks_not_assessed == 2
    assert (row.listed, row.not_listed) == (1, 1)  # the PCA itself did run


@pytest.mark.xfail(strict=True, reason="ticket 26 review: not built yet")
def test_the_listing_follows_the_config_order_and_keeps_the_clean_row_apart():
    # Planted error (bug review): a case named like the clean row merged into it (and crashed);
    # rows were sorted by name, not in the config's case order as the catch-rate rows are.
    pca = {"status": "assessed", "compared": ["a", "b"], "listed": []}
    cases = [{"name": "within"}, {"name": "clean datasets"}]
    outcomes = [
        outcome("clean datasets", [swap(["a", "b"], [True, True])], pca),
        outcome("within", [{**swap(["a", "b"], [True, True]), "type": "swap within group"}], pca),
        outcome(None, [], pca),
    ]

    rows = evaluate.pca_listing(outcomes, cases)

    assert [r.name for r in rows] == [
        "within (control, linked)",
        "clean datasets (linked)",
        "clean datasets",
    ]
    assert rows[-1].missed_by_swap_checks is None and rows[1].missed_by_swap_checks == 2


@pytest.mark.slow
def test_the_eval_runs_the_pca_and_reports_the_listing_apart_from_the_catch_rates(tmp_path, plink2):
    result = run_eval(eval_config(tmp_path, cases=[with_pca(BETWEEN)], seeds=(1,)))

    rows = {r.name: r for r in result.pca_listing}
    swapped = [r for name, r in rows.items() if name.startswith("swap between groups")]
    assert sum(r.samples for r in swapped) == 2  # one swap: two swapped samples
    # The PCA really ran: the swapped samples were compared, not all "not in the PCA".
    assert sum(r.listed + r.not_listed for r in swapped) >= 1
    assert rows["clean datasets"].samples > 0
    # The catch-rate rows are unchanged: no PCA row among them.
    assert all("PCA" not in c.name for c in result.cases)
    text = result.summary_md.read_text(encoding="utf-8")
    pca_part = text.split("## PCA:")[1].split("## Needs director approval")[0]
    assert "not a swap check" in pca_part and "| clean datasets |" in pca_part
