"""Shared test helpers: write tiny hand-made inputs for the QC run seam."""

from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = REPO_ROOT / "config" / "qc_default.toml"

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
    return {"vcf": vcf, "sheet": sheet, "config": DEFAULT_CONFIG, "out": tmp_path / "out"}
