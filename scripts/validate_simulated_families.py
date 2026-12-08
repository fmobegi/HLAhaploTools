"""Score `hlahaplotools families` against simulated families with known haplotypes.

    uv run python scripts/validate_simulated_families.py FAMILY_TABLE truth_founders.tsv truth_errors.tsv RESULTS_DIR

The first three files come from `scripts/simulate.py --format families`; RESULTS_DIR
is the output of `hlahaplotools families` on the table, at two-field resolution.

Every allele of every parental haplotype is counted as correct, wrong or unassigned
(LOCUS*? or a family without phase). A parent's two haplotypes may be written in either
order, but each one is compared as a whole, so a switch of phase counts as an error.
An absent gene (LOCUS*NNNN) is not counted unless an allele was assigned to it.
Only the standard library is used.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

EXTENDED = {"E", "F", "G", "H", "J", "MICA", "MICB"}


def score(predicted: str, truth: str) -> Counter:
    """Counts of (group, outcome) for one haplotype against the true one."""
    out: Counter = Counter()
    called = dict(x.split("*", 1) for x in predicted.split("~") if x)
    for item in truth.split("~"):
        locus, allele = item.split("*", 1)
        got = called.get(locus, "?")
        if allele == "NNNN" and got in ("NNNN", "?"):
            continue
        outcome = "unassigned" if got == "?" else "correct" if got == allele else "wrong"
        out["extended" if locus in EXTENDED else "classical", outcome] += 1
    return out


def best(predicted: list[str], truth: list[str]) -> Counter:
    """The order of a parent's two haplotypes that agrees best with the truth."""
    orders = [score(predicted[0], truth[i]) + score(predicted[1], truth[1 - i]) for i in (0, 1)]
    return min(orders, key=lambda c: sum(n for (_, o), n in c.items() if o == "wrong"))


def rows(path: Path, delimiter: str = "\t"):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.reader(f, delimiter=delimiter)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("table", "truth_founders", "truth_errors", "results"):
        ap.add_argument(name, type=Path)
    args = ap.parse_args()

    typed = {(r[0], r[1]) for r in rows(args.table, ",") if r[1] in ("F", "M")}
    truth = {(r[0], r[1]): r[2:4] for r in rows(args.truth_founders)}
    planted = {(r[0], r[2]) for r in rows(args.truth_errors)}
    flags = list(rows(args.results / "flags.tsv"))[1:]
    flagged = {r[0] for r in flags}
    with (args.results / "phases.tsv").open(newline="") as f:
        phases = {r["family"]: r for r in csv.DictReader(f, delimiter="\t")}

    totals: dict[tuple[str, str], Counter] = {}
    for (fam, role), haps in truth.items():
        row = phases.get(fam, {})
        predicted = [row.get(k) or "" for k in (("hap_A", "hap_B") if role == "F" else ("hap_C", "hap_D"))]
        parent = "typed parent" if (fam, role) in typed else "untyped parent"
        family = "family with a planted problem" if any(p[0] == fam for p in planted) else "family without"
        totals.setdefault((family, parent), Counter()).update(best(predicted, haps))

    print("families:", len(phases), dict(Counter(r["status"] for r in phases.values())))
    print("\nparental alleles\tparent\tloci\tcorrect\twrong\tunassigned")
    for (family, parent), c in sorted(totals.items()):
        for group in ("classical", "extended"):
            n = [c[group, o] for o in ("correct", "wrong", "unassigned")]
            print(f"{family}\t{parent}\t{group}\t{n[0]}\t{n[1]}\t{n[2]}")

    print("\nplanted problem\tfamilies\tflagged by the audit")
    for kind in sorted({k for _, k in planted}):
        fams = {f for f, k in planted if k == kind}
        print(f"{kind}\t{len(fams)}\t{len(fams & flagged)}")
    clean = set(phases) - {f for f, _ in planted}
    print(f"\nfamilies without a planted problem that were flagged: {len(clean & flagged)} of {len(clean)}")


if __name__ == "__main__":
    main()
