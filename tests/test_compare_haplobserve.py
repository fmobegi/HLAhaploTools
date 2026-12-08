"""Family phasing against HaplObserve on the simulated families in examples/simulated_families."""

import shutil

import pytest
from conftest import DERIVED, ROOT, needs_derived

HOME = ROOT / "reference" / "haplObserve"
DATA = ROOT / "examples" / "simulated_families"

pytestmark = [
    needs_derived,
    pytest.mark.skipif(not (HOME / "lib").exists() or not shutil.which("java"), reason="needs Java and HaplObserve"),
]


def test_no_wrong_alleles_where_haplobserve_can_be_compared(tmp_path):
    from compare_haplobserve import compare

    totals = compare(DATA, HOME, tmp_path / "out", ["--nomenclature", str(DERIVED)])
    ours, theirs = totals["HLAhaploTools", "without"], totals["HaplObserve", "without"]
    assert ours["wrong"] == 0
    assert ours["correct"] > 0 and theirs["correct"] > 0  # both outputs were read
