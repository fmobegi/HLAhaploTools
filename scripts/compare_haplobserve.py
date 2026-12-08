"""Family phasing: HLAhaploTools against HaplObserve on simulated families with known haplotypes.

    uv run python scripts/compare_haplobserve.py examples/simulated_families \\
        --haplobserve reference/haplObserve --out bench/haplobserve

HaplObserve (https://github.com/ihiw/haplObserve) is not part of this repository: unpack a
release into reference/haplObserve, so that it has a lib/ folder. It needs Java.

HaplObserve works on the classical loci of families with both parents and at least one child,
so both tools are given exactly those families and the eleven classical loci. Every allele of
every parental haplotype is counted as correct, wrong or unassigned (HLAhaploTools: LOCUS*?;
HaplObserve: NoMatch), as in validate_simulated_families.py.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from validate_simulated_families import best, rows

LOCI = ["A", "C", "B", "DRB5", "DRB4", "DRB3", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1"]
DRB345 = ("DRB3", "DRB4", "DRB5")
ROLE = {"F": "father", "M": "mother"}


def eligible(table: Path) -> dict[str, list[dict[str, str]]]:
    """Families with both parents and at least one child."""
    fams = defaultdict(list)
    with table.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            fams[r["FAMILY_ID"]].append(r)
    return {k: v for k, v in fams.items() if {"F", "M"} <= {r["Family_Member"] for r in v} and len(v) > 2}


def write_inputs(fams, gl: Path, table: Path) -> None:
    """The same typings as HaplObserve's GL string file and as a family table."""
    cols = [f"{l}_{i}" for l in LOCI for i in (1, 2)]
    with gl.open("w", newline="\n") as g, table.open("w", newline="\n") as t:
        g.write("Labcode,Family Id,Sampleid,Relation,Gl String,Country\n")
        t.write(",".join(["FAMILY_ID", "Family_Member", *cols]) + "\n")
        for fam, members in fams.items():
            for r in members:
                who, parts = r["Family_Member"], []
                for locus in LOCI:
                    alleles = [a for a in (r[f"{locus}_1"], r[f"{locus}_2"]) if a]
                    if len(alleles) == 1 and locus not in DRB345:
                        alleles *= 2  # a blank second allele means homozygous
                    if alleles:
                        parts.append("+".join("HLA-" + a for a in alleles))
                g.write(f"SIM,{fam},{fam}-{who},{ROLE.get(who, 'child')},{'^'.join(parts)},SIM\n")
                t.write(",".join([fam, who, *(r[c] for c in cols)]) + "\n")


def haplobserve_haplotype(row: dict[str, str]) -> str:
    """One row of HaplObserve's summary table as LOCUS*allele~... names."""
    out = []
    for locus in LOCI:
        if locus in DRB345:
            gene, _, allele = row["HLA-DRB345"].removeprefix("HLA-").partition("*")
            value = "?" if "NoMatch" in allele else allele if gene == locus else "NNNN"
        else:
            value = row[f"HLA-{locus}"].partition("*")[2]
            value = "?" if not value or "NoMatch" in value else value
        out.append(f"{locus}*{value}")
    return "~".join(out)


def run_haplobserve(home: Path, base: Path) -> dict[tuple[str, str], list[str]]:
    jars = str(home.resolve() / "lib" / "*")
    subprocess.run(
        ["java", "-cp", jars, "workshop.haplotype.HaplotypeTableDriver", "-b", base.name, "-fam"],
        cwd=base.parent,
        check=True,
        capture_output=True,
    )
    haps: dict[tuple[str, str], list[str]] = defaultdict(list)
    for path in base.glob("haplotype/*/*_Haplotype_Summary_Table_*.csv"):
        with path.open(newline="") as f:
            for r in csv.DictReader(f):
                if r["Relation"] in ("father", "mother"):
                    key = (r["Family_ID"], "F" if r["Relation"] == "father" else "M")
                    haps[key].append(haplobserve_haplotype(r))
    return haps


def run_hlahaplotools(table: Path, out: Path, extra: list[str]) -> dict[tuple[str, str], list[str]]:
    loci = ",".join(f"{l}:2f" for l in LOCI)
    cmd = [sys.executable, "-m", "hlahaplotools", "families", str(table), "--loci", loci, "-o", str(out), "-q", *extra]
    subprocess.run(cmd, check=True, capture_output=True)
    haps = {}
    with (out / "phases.tsv").open(newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            haps[r["family"], "F"] = [r["hap_A"], r["hap_B"]]
            haps[r["family"], "M"] = [r["hap_C"], r["hap_D"]]
    return haps


def compare(data: Path, home: Path, out: Path, extra: list[str]) -> dict[tuple[str, str], Counter]:
    """(tool, family group) -> counts of correct, wrong and unassigned parental alleles."""
    if out.exists():
        shutil.rmtree(out)  # HaplObserve appends to the results of an earlier run
    base = out / "haplobserve"
    (base / "collective").mkdir(parents=True)
    fams = eligible(data / "families.dat")
    write_inputs(fams, base / "collective" / "gl_strings_sim.csv", out / "classical.csv")
    results = {
        "HaplObserve": run_haplobserve(home, base),
        "HLAhaploTools": run_hlahaplotools(out / "classical.csv", out / "hlahaplotools", extra),
    }
    planted = {r[0] for r in rows(data / "truth_errors.tsv")}
    totals: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for fam, role, *truth in rows(data / "truth_founders.tsv"):
        if fam not in fams:
            continue
        truth = ["~".join(x for x in h.split("~") if x.split("*")[0] in LOCI) for h in truth]
        group = "with a planted problem" if fam in planted else "without"
        for tool, haps in results.items():
            predicted = (haps.get((fam, role), []) + ["", ""])[:2]
            for (_, outcome), n in best(predicted, truth).items():
                totals[tool, group][outcome] += n
    return totals


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data", type=Path, help="folder with families.dat, truth_founders.tsv and truth_errors.tsv")
    ap.add_argument("--haplobserve", type=Path, default=Path("reference/haplObserve"))
    ap.add_argument("--out", type=Path, default=Path("bench/haplobserve"))
    ap.add_argument("--nomenclature", help="passed on to hlahaplotools")
    args = ap.parse_args()
    extra = ["--nomenclature", args.nomenclature] if args.nomenclature else []

    totals = compare(args.data, args.haplobserve, args.out, extra)
    fams = eligible(args.data / "families.dat")
    print(f"{len(fams)} families, {sum(map(len, fams.values()))} people\n")
    print("tool\tfamilies\tcorrect\twrong\tunassigned")
    for (tool, group), c in sorted(totals.items(), key=lambda x: (x[0][1] != "without", x[0][0])):
        print(f"{tool}\t{group}\t{c['correct']}\t{c['wrong']}\t{c['unassigned']}")


if __name__ == "__main__":
    main()
