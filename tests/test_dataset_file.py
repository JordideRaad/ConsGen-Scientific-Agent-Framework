"""Ticket 30, D3: dataset limitations from a separate dataset file (`--dataset`).

DECISION (director, 2026-11-28, ticket 30): what is known about a dataset's origin (for
example that its authors already filtered it, or that the sex chromosomes cannot be
identified) lives in a dataset file, not in the code. Each [[limitation]] has a label
(DECISION, STANDARD, ASSUMPTION or PARAMETER) and a text; the report lists them in section 9
and the provenance record lists the file with its checksum.
"""

import json
import subprocess
import sys

import pytest

from sciagent.errors import QcInputError
from sciagent.qc import run_qc

DATASET = """[dataset]
name = "Test dataset"

[[limitation]]
label = "DECISION"
text = "The input VCF was already filtered by its authors."

[[limitation]]
label = "ASSUMPTION"
text = "Z/W-linked loci cannot be identified and are kept."
"""


def write(folder, text):
    path = folder / "dataset.toml"
    path.write_text(text, encoding="utf-8")
    return path


def run(tiny_inputs, dataset):
    return run_qc(
        tiny_inputs["vcf"],
        tiny_inputs["sheet"],
        tiny_inputs["config"],
        tiny_inputs["out"],
        pca=False,
        pdf=False,
        dataset=dataset,
    )


def test_the_dataset_limitations_are_listed_in_section_9_and_in_the_provenance(
    tiny_inputs, tmp_path, plink2
):
    dataset = write(tmp_path, DATASET)

    result = run(tiny_inputs, dataset)

    text = result.report_path.read_text(encoding="utf-8")
    section_9 = text.split("## 9. Limitations")[1].split("## 10.")[0]
    assert "Dataset limitations (dataset file `dataset.toml`, Test dataset):" in section_9
    assert "- DECISION: The input VCF was already filtered by its authors." in section_9
    assert "- ASSUMPTION: Z/W-linked loci cannot be identified and are kept." in section_9
    record = json.loads(result.provenance_path.read_text(encoding="utf-8"))
    assert "dataset" in {i["role"] for i in record["inputs"]}


def test_without_a_dataset_file_section_9_has_no_dataset_limitations(tiny_inputs, plink2):
    result = run(tiny_inputs, None)

    assert "Dataset limitations" not in result.report_path.read_text(encoding="utf-8")


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (DATASET.replace('label = "ASSUMPTION"', 'label = "GUESS"'), "GUESS"),  # not a label
        (DATASET.replace('text = "Z/W', 'txt = "Z/W'), "txt"),  # a typo in a key
        (DATASET.replace('"The input VCF was already filtered by its authors."', '""'), "empty"),
        ("[dataset]\nname = 1\n", "name"),  # not text
        ("[datset]\n", "datset"),  # a typo in the section
        ("not toml = = 1", "TOML"),
    ],
)
def test_a_badly_written_dataset_file_is_refused_before_any_output(
    tiny_inputs, tmp_path, text, message
):
    with pytest.raises(QcInputError, match=message):
        run(tiny_inputs, write(tmp_path, text))
    assert not tiny_inputs["out"].exists()


def test_a_missing_dataset_file_is_refused(tiny_inputs, tmp_path):
    with pytest.raises(QcInputError, match="dataset file not found"):
        run(tiny_inputs, tmp_path / "missing.toml")


def test_the_qc_command_takes_a_dataset_file(tiny_inputs, tmp_path, plink2):
    dataset = write(tmp_path, DATASET)
    done = subprocess.run(
        [sys.executable, "-m", "sciagent", "qc", "--vcf", str(tiny_inputs["vcf"]),
         "--samples", str(tiny_inputs["sheet"]), "--config", str(tiny_inputs["config"]),
         "--out", str(tiny_inputs["out"]), "--dataset", str(dataset)],
        capture_output=True, text=True,
    )  # fmt: skip

    assert done.returncode == 0, done.stderr
    (report,) = tiny_inputs["out"].glob("qc_tiny_*.md")
    assert "Dataset limitations" in report.read_text(encoding="utf-8")


def test_check_provenance_notices_a_changed_dataset_file(tiny_inputs, tmp_path, plink2):
    # The dataset file is an input like the VCF: editing it after the run is reported.
    from sciagent.reviewtools import check_provenance

    dataset = write(tmp_path, DATASET)
    result = run(tiny_inputs, dataset)
    dataset.write_text(DATASET + "\n# edited after the run\n", encoding="utf-8")

    checks = check_provenance(result.report_path)

    failed = [c.item for c in checks if c.ok is False]
    assert failed and all("dataset" in item for item in failed)


def test_a_dataset_path_given_as_text_works(tiny_inputs, tmp_path, plink2):
    # Code review (ticket 30): run_qc takes paths as text like its other inputs.
    dataset = write(tmp_path, DATASET)

    result = run(tiny_inputs, str(dataset))

    assert "Dataset limitations" in result.report_path.read_text(encoding="utf-8")
