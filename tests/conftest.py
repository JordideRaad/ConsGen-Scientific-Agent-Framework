"""Shared test helpers: write tiny hand-made inputs for the QC run seam."""

import atexit
import os
import re
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]

# Tests run in parallel (pytest-xdist): cap each PLINK 2 run's memory so that many runs at
# once fit in RAM (PLINK 2 would otherwise reserve half the machine's memory each time).
os.environ.setdefault("SCIAGENT_PLINK_MEMORY_MB", "700")  # PLINK 2 minimum is 640
DEFAULT_QC_CONFIG = REPO_ROOT / "config" / "qc_default.toml"


def _write_test_config() -> Path:
    """The default thresholds, except T13 (min_retained_sites) = 1 and T17
    (min_shared_sites) = 1: the hand-made test
    datasets have 3 to 600 sites, far fewer than the default minimum, and the check tests
    need them assessed. test_too_few_sites checks that T13 is the only difference."""
    text = DEFAULT_QC_CONFIG.read_text(encoding="utf-8")
    text = text.replace("min_retained_sites = 1000", "min_retained_sites = 1")
    text = text.replace("min_shared_sites = 1000", "min_shared_sites = 1")
    folder = Path(tempfile.mkdtemp(prefix="sciagent_tests_"))
    atexit.register(shutil.rmtree, folder, ignore_errors=True)  # removed when tests end
    path = folder / "qc_test.toml"
    path.write_text(text, encoding="utf-8")
    return path


QC_TEST_CONFIG = _write_test_config()

# The test config with the absolute rule for the extreme kinship pattern (T18 = 0, T11
# applies), for the tests of that rule (ticket 26: the default became T18 = 3).
ABSOLUTE_RULE_CONFIG = QC_TEST_CONFIG.with_name("qc_test_absolute.toml")
_absolute, _changed = re.subn(
    r"(?m)^extreme_kinship_relative_mads = [0-9.]+",
    "extreme_kinship_relative_mads = 0",
    QC_TEST_CONFIG.read_text(encoding="utf-8"),
)
assert _changed == 1, "the test config has no T18 line to set to 0"
ABSOLUTE_RULE_CONFIG.write_text(_absolute, encoding="utf-8")

# Three samples, four sites. Missing genotypes are "./." or ".".
#   S1: no missing genotypes        -> missingness 0/4 = 0.0
#   S2: missing at site 2           -> missingness 1/4 = 0.25
#   S3: missing at sites 3 and 4    -> missingness 2/4 = 0.5
TINY_VCF = """\
##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP:AD\t0/0:10:10,0\t0/1:12:6,6\t1/1:8:0,8
1\t200\t.\tC\tT\t.\tPASS\t.\tGT:DP:AD\t0/1:9:5,4\t./.:.:.\t0/0:11:11,0
2\t300\t.\tG\tA\t.\tPASS\t.\tGT:DP:AD\t1|1:15:0,15\t0|0:14:14,0\t./.:0:0,0
2\t400\t.\tT\tC\t.\tPASS\t.\tGT:DP:AD\t0/0:7:7,0\t0/1:10:5,5\t.
"""

TINY_SHEET = """\
sample_id,individual_id,sampling_group,sex,batch
S1,I1,north,F,plate1
S2,I2,north,M,plate1
S3,I3,south,unknown,plate2
"""


@pytest.fixture
def plink2():
    """The PLINK 2 binary. Tests that need it are skipped (never passed) if it is missing."""
    from sciagent.errors import ToolNotFoundError
    from sciagent.plink import find_plink2

    try:
        return find_plink2()
    except ToolNotFoundError as error:
        pytest.skip(f"PLINK 2 not available: {error}")


@pytest.fixture
def tiny_inputs(tmp_path):
    """Write the tiny VCF and sample sheet to a temporary folder.

    Returns a dict with the input paths and an output folder that does not exist yet.
    Tests that complete a QC run also need the plink2 fixture; tests of input errors do
    not, because inputs are checked before PLINK 2 is looked for.
    """
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    vcf = inputs / "tiny.vcf"
    vcf.write_text(TINY_VCF, encoding="utf-8")
    sheet = inputs / "samples.csv"
    sheet.write_text(TINY_SHEET, encoding="utf-8")
    return {"vcf": vcf, "sheet": sheet, "config": QC_TEST_CONFIG, "out": tmp_path / "out"}


# --- Hand-made datasets from genotype arrays (sample and pair checks) ---------------

HEADER = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
)
CODE = {0: "0/0", 1: "0/1", 2: "1/1", -1: "./."}


def write_dataset(folder, groups, genotypes, depths=None, chroms=None):
    """Write a VCF and sheet. groups: [(name, n individuals)]; genotypes: sites x samples
    array of ALT counts (0, 1, 2, or -1 for missing); depths: same shape (default 10);
    chroms: the CHROM of each site (default "1" for every site)."""
    samples, rows = [], []
    for group, n in groups:
        for k in range(1, n + 1):
            samples.append(f"{group}{k}")
            rows.append(f"{group}{k},{group}{k},{group},unknown,b1")
    genotypes = np.asarray(genotypes)
    depths = np.full(genotypes.shape, 10) if depths is None else np.asarray(depths)
    lines = [
        HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)
    ]
    for i in range(genotypes.shape[0]):
        cells = [f"{CODE[int(g)]}:{int(d)}" for g, d in zip(genotypes[i], depths[i], strict=True)]
        chrom = "1" if chroms is None else chroms[i]
        lines.append(f"{chrom}\t{(i + 1) * 100}\t.\tA\tG\t.\tPASS\t.\tGT:DP\t" + "\t".join(cells))
    vcf, sheet = folder / "data.vcf", folder / "samples.csv"
    vcf.write_text("\n".join(lines) + "\n", encoding="utf-8")
    sheet.write_text(
        "sample_id,individual_id,sampling_group,sex,batch\n" + "\n".join(rows) + "\n",
        encoding="utf-8",
    )
    return vcf, sheet


def hwe_genotypes(rng, n_samples, n_sites, low=0.2, high=0.8):
    """Random genotypes in Hardy-Weinberg proportions, ALT frequency between low and high."""
    p = rng.uniform(low, high, size=(n_sites, 1))
    return rng.binomial(2, p, size=(n_sites, n_samples))
