# Reproducing the analyses

The analyses of the accompanying manuscript are scripts in [scripts/](../scripts); the results are reported in the manuscript, not here. Every benchmark runs from one command, into one folder, on a laptop or a cluster node. The benchmarks need Linux (on Windows, use WSL): they cap and measure memory with Linux tools, and Hapl-o-Mat is built with `make`.

```bash
uv run python scripts/benchmark.py all --out runs/run1 --real COHORT.dat --threads 1,8 --rscript Rscript
uv run python scripts/benchmark.py pack --out runs/run1 --real COHORT.dat   # runs/run1_metrics.tar.gz
```

`all` runs each step in turn (`run`, `run-extra`, `extended`, `multistart`, `bootstrap`, `full-cohort`, `stats`, `plasmode`, `completion`, `missing`, `haplostats`, `report`; each is also a subcommand) and records exit codes and times in `steps.tsv` and the machine in `environment.json`. Use `--steps` or `--skip` to run part of it, `--haplomat`, `--pypop` and `--rscript` to point at the other tools, and `--plasmode-reps` for more plasmode replicates. `pack` keeps the metrics (JSON, TSV, logs, estimated frequencies), leaves out every typing file, and replaces the cohort's sample IDs (from `--real`) wherever logs or `run.json` name an individual. The comparison tools are installed separately: Hapl-o-Mat (`make -C reference/Hapl-o-Mat`, or `--haplomat PATH`), PyPop (`--pypop PATH`) and the R package haplo.stats (`--rscript`).

| Script                           | What it checks                                                                        |
| -------------------------------- | ------------------------------------------------------------------------------------- |
| `compare_haplomat.py`          | Agreement with Hapl-o-Mat on its example populations (run by the test suite)          |
| `validate_missing.py`          | Estimation with untyped and half-typed loci, against simulated truth                  |
| `plasmode.py`                  | Accuracy at the size and missingness of a real cohort                                 |
| `completion_truth.py`          | Linked against exhaustive completion of untyped loci                                  |
| `validate_family_estimates.py` | Estimation from founders, with and without family phase                               |
| `validate_pedigrees.py`        | Phasing of real pedigrees with members left out                                       |
| `validate_family_em.py`        | The EM on family members treated as unrelated, scored against the pedigree haplotypes |
| `validate_rebuilt_parents.py`  | Parents hidden and rebuilt from their children, scored against their own typing       |
| `validate_em_segregation.py`   | Every tool's EM on unrelated founders, scored against pedigree-derived haplotype pairs |
| `validate_audit.py`            | Pedigree checks on simulated families with planted problems                           |
| `simulate.py`                  | Simulated populations or families with known haplotype frequencies                    |
| `compare_haplobserve.py`       | Family phasing against HaplObserve on the simulated families                          |
| `validate_simulated_families.py` | Family phasing and checks scored against simulated families with known haplotypes   |

## Simulated families at 18 MHC loci

`examples/simulated_families/` can be shared and checked by anyone, unlike a clinical family cohort. Its haplotypes are random combinations of real allele names, with DRB3, DRB4 and DRB5 following DRB1; it has no real linkage disequilibrium and no real people. It was made with:

```bash
uv run python scripts/simulate.py out/ --format families --samples 100 --children 1-4     --loci F,G,H,A,J,E,C,B,MICA,MICB,DRB5,DRB4,DRB3,DRB1,DQA1,DQB1,DPA1,DPB1     --missing F:0.05,G:0.05,H:0.05,J:0.2,E:0.05,MICA:0.05,MICB:0.05 --missing-parent 0.15     --errors recombinant:0.03,typo:0.01,other_father:0.02 --blank-homozygous 0.3 --seed 18
```

Phase and score it:

```bash
hlahaplotools families examples/simulated_families/families.dat     --loci F:2f,G:2f,H:2f,A:2f,J:2f,E:2f,C:2f,B:2f,MICA:2f,MICB:2f,DRB5:2f,DRB4:2f,DRB3:2f,DRB1:2f,DQA1:2f,DQB1:2f,DPA1:2f,DPB1:2f -o results/simulated
uv run python scripts/validate_simulated_families.py examples/simulated_families/families.dat     examples/simulated_families/truth_founders.tsv examples/simulated_families/truth_errors.tsv results/simulated
```

In the 83 families without a planted problem every assigned parental allele is correct. Some planted problems cannot be seen from the typings, for example a recombinant only child, and those families can carry wrong parental haplotypes without a flag.

To compare the family phasing with [HaplObserve](https://github.com/ihiw/haplObserve), unpack one of its releases into `reference/haplObserve` (it needs Java) and run:

```bash
uv run python scripts/compare_haplobserve.py examples/simulated_families --out bench/haplobserve
```

HaplObserve works on families with both parents and at least one child, at the classical loci, so both tools get those 75 families at the eleven classical loci. In the families without a planted problem neither assigns a wrong allele; HaplObserve assigns all 2,248 and HLAhaploTools leaves 4 unassigned (DQA1 in one family where parents and children all carry the same two alleles). In those with a planted problem HLAhaploTools gets 297 right and 5 wrong with 78 unassigned, HaplObserve 346 right and 22 wrong with 14 unassigned.

## Validating against families

A family cohort gives each person's haplotypes from inheritance, without any EM, so it can test both halves of the tool. With a family table `FAMILIES.csv`:

```bash
# family phasing and the pedigree checks (the reference for the next steps)
hlahaplotools families FAMILIES.csv --loci A:2f,C:2f,B:2f,DRB1:2f,DQB1:2f -o results/families

# 1. rebuild typed parents from their children and score them against their own typing
uv run python scripts/validate_rebuilt_parents.py FAMILIES.csv --out bench/rebuilt_parents

# 2. the EM of every tool against the pedigree-derived pairs of unrelated founders
uv run python scripts/validate_em_segregation.py founders FAMILIES.csv -o bench/seg/founders.dat
uv run python scripts/benchmark.py run --out bench/seg --real bench/seg/founders.dat --sizes "" \
    --real-sets B~C,A~C~B,DRB1~DQB1,A~C~B~DRB1,A~C~B~DRB1~DQB1 --threads 8
uv run python scripts/bench_haplostats.py --out bench/seg/haplostats \
    --cases "$(ls -d bench/seg/cases/*/ | sed 's:/$::' | paste -sd, -)"
uv run python scripts/validate_em_segregation.py score --bench bench/seg --families results/families
```

`validate_rebuilt_parents.py` uses the families in which both parents and a child are typed and the pedigree checks find no problem, and reports families with a recombination or an inconsistent locus apart. `validate_em_segregation.py founders --exclude-flags results/families/flags.tsv` leaves out families with an excluded parent or a possible duplicate, for a sensitivity analysis. Frequencies are estimated with each founder included, and only founders heterozygous at two or more loci are scored.
