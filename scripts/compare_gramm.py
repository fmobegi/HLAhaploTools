"""Family phasing by GRAMM on the simulated families, scored like the other tools.

    python scripts/compare_gramm.py examples/simulated_families --gramm PATH/TO/py-grimm --out bench/gramm

GRAMM (https://github.com/nmdp-bioinformatics/py-grimm, folder gram/) is not part of this
repository: clone it, and run this script with a Python 3.11 environment that has
py-grimm 0.0.7, py-graph-imputation 1.0.0, py-ard 0.8.2, networkx and matplotlib.

GRAMM works at HLA-A, -B, -C, -DRB1 and -DQB1 and needs a haplotype frequency table. For
the simulated families the table is counted from the true founder haplotypes, which favours
GRAMM; --frequencies takes an hfs.dat file instead. As in compare_haplobserve.py, only
families with both parents and at least one child are scored.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import gzip
import io
import json
import os
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

from validate_simulated_families import best, rows

LOCI = ["A", "B", "C", "DRB1", "DQB1"]
HEADER = ["FAMCODE", "BIRTHSEQ", "A1", "A2", "B1", "B2", "C1", "C2", "DRB11", "DRB12", "DQB11", "DQB12"]


def five(haplotype: str) -> str:
    """The five GRAMM loci of a LOCUS*allele~... haplotype, in GRAMM's order."""
    alleles = dict(x.split("*", 1) for x in haplotype.split("~") if "*" in x)
    return "~".join(f"{l}*{alleles.get(l, '?')}" for l in LOCI)


def gramm_rows(number: int, members: list[dict[str, str]]) -> list[list[str]]:
    out = []
    for r in members:
        who = r["Family_Member"]
        who = who if who in ("F", "M") else who.lstrip("C")
        cells = [(r.get(f"{l}_{i}") or "").split("*")[-1] for l in LOCI for i in (1, 2)]
        out.append([str(number), who, *cells])
    return out


def run_gramm(families, frequencies: dict[str, float], source: Path, work: Path):
    """family -> [father 1, father 2, mother 1, mother 2] of GRAMM's most probable solution.

    Families that GRAMM rejects or fails on are missing from the result.
    """
    # GRAMM builds a py-ard object for the newest IPD-IMGT/HLA release, which the py-ard of its
    # time (0.8) can no longer read: give it release 3.51.0, built once.
    import pyard

    ard = pyard.ARD("3510")
    pyard.ARD = lambda *args, **kwargs: ard

    sys.path.insert(0, str(source.resolve()))
    from gram.source.main import run_all
    from graph_generation.generate_hpf import produce_hpf
    from grim import grim

    if work.exists():
        shutil.rmtree(work)
    (work / "freqs").mkdir(parents=True)
    with gzip.open(work / "freqs" / "CAU.freqs.gz", "wt") as f:
        f.write("Haplo,Count,Freq\n")
        for hap, freq in frequencies.items():
            f.write(f"{hap},{max(1, round(freq * 100000))},{freq}\n")
    conf = json.loads((source / "gram" / "conf" / "grim_conf_copy.json").read_text())
    conf.update(freq_data_dir="freqs", pops_count_file="output/pop_ratio.txt")
    (work / "grim.json").write_text(json.dumps(conf))

    here, argv = Path.cwd(), sys.argv
    os.chdir(work)
    sys.argv = argv[:1]  # parts of GRIMM read the command line themselves
    results, failed = {}, {}
    try:
        quiet = io.StringIO()
        with contextlib.redirect_stdout(quiet):
            Path("output").mkdir()
            produce_hpf("grim.json")
            grim.graph_freqs(conf_file="grim.json")
        numbered = dict(enumerate(families, 1))  # GRAMM needs numeric family codes

        def attempt(numbers: list[int], tag: str, conf_name: str = "grim.json") -> None:
            """All these families in one run; if GRAMM raises, run each half on its own."""
            out = Path(f"run_{tag}")
            out.mkdir()
            table = out / "input.csv"
            with table.open("w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(HEADER)
                for n in numbers:
                    writer.writerows(gramm_rows(n, families[numbered[n]]))
            try:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    run_all(str(table), LOCI, str(out), False, {}, conf_name, False)
            except Exception as e:
                if len(numbers) == 1:
                    failed[numbered[numbers[0]]] = type(e).__name__
                    return
                half = len(numbers) // 2
                attempt(numbers[:half], tag + "a", conf_name)
                attempt(numbers[half:], tag + "b", conf_name)
                return
            with (out / "results.csv").open(newline="") as f:
                for row in csv.DictReader(f):  # the most probable solution of a family comes first
                    family = numbered[int(row["FAMCODE"])]
                    results.setdefault(family, [row[k] for k in ("HAP_F1", "HAP_F2", "HAP_M1", "HAP_M2")])
            print(f"GRAMM: {len(numbers)} families done", file=sys.stderr, flush=True)

        attempt(list(numbered), "all")
        # GRAMM keeps 10 haplotype pairs per parent; for a family it cannot explain with those
        # it is designed to try again with 1000.
        rejected = [n for n, family in numbered.items() if family not in results and family not in failed]
        if rejected:
            (Path("grim1000.json")).write_text(json.dumps({**conf, "number_of_results": 1000}))
            attempt(rejected, "again", "grim1000.json")
    finally:
        os.chdir(here)
        sys.argv = argv
    return results, failed


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data", type=Path, help="folder with families.dat, truth_founders.tsv and truth_errors.tsv")
    ap.add_argument("--gramm", type=Path, required=True, help="clone of py-grimm")
    ap.add_argument("--frequencies", type=Path, help="hfs.dat to use instead of the true founder haplotypes")
    ap.add_argument("--out", type=Path, default=Path("bench/gramm"))
    args = ap.parse_args()

    fams = defaultdict(list)
    with (args.data / "families.dat").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            fams[r["FAMILY_ID"]].append(r)
    fams = {k: v for k, v in fams.items() if {"F", "M"} <= {r["Family_Member"] for r in v} and len(v) > 2}

    truth = list(rows(args.data / "truth_founders.tsv"))
    if args.frequencies:
        freqs = {}
        for line in args.frequencies.read_text().splitlines():
            hap, freq = line.split("\t")[:2]
            freqs[five(hap)] = float(freq)
    else:
        counts = Counter(five(h) for _, _, *haps in truth for h in haps)
        freqs = {h: n / sum(counts.values()) for h, n in counts.items()}

    haps, failed = run_gramm(fams, freqs, args.gramm, args.out)
    planted = {r[0] for r in rows(args.data / "truth_errors.tsv")}
    totals: dict[str, Counter] = defaultdict(Counter)
    for fam, role, *true_haps in truth:
        if fam not in fams:
            continue
        i = 0 if role == "F" else 2
        predicted = [five(h) for h in haps[fam][i : i + 2]] if fam in haps else ["", ""]
        group = "with a planted problem" if fam in planted else "without"
        for (_, outcome), n in best(predicted, [five(h) for h in true_haps]).items():
            totals[group][outcome] += n
    print(f"{len(fams)} families, {len(haps)} with a GRAMM result, {len(failed)} stopped with an error\n")
    print("families\tcorrect\twrong\tunassigned")
    for group in ("without", "with a planted problem"):
        c = totals[group]
        print(f"{group}\t{c['correct']}\t{c['wrong']}\t{c['unassigned']}")


if __name__ == "__main__":
    main()
