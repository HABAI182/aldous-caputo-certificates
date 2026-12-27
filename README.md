# Certificates for the Aldous-Caputo spectral gap inequality, n = 7 and n = 8

This archive holds exact sum-of-squares certificates, the programs that check them, and the logs of the checks.

## Smaller offline download

See [distribution instructions](DISTRIBUTION.md) for the main package (16 bounds) and the optional archive with three additional certificate files. Use the supplied restore command to reconstruct and check all original hashes.

## Compact alternate certificates

The two degree-six certificates for (5,2) and (4,4) are additional proofs of the same two bounds. The original files and jobs remain available. There are 19 files for 16 distinct statements including the two versions of (5,2,1). Run the two new deterministic checks, two modular checks and two rejection tests with:

    sh scripts/reproduce.sh --group compact
    # Windows PowerShell
    .\scripts\reproduce.ps1 --group compact

The new certificates only require sizes 2,4,5 and 2,4 respectively. The checked two-row identity expresses each triple operator as two thirds of the sum of its three pair operators. Sizes above the first row are removed by the size reduction lemma before applying the certificate. The positive pairing with an equivariant quintic replaces the fixed degree-seven multiplier. The second checkers test polynomial identities at samples and are probabilistic.

## Statement

For `A ⊆ [n]` let `L_A = 1 - P_A`, where `P_A` is the average of all permutations of `A`, and `L(w) = Σ_A w_A L_A` for weights `w_A ≥ 0`. Let `gap_μ(w)` be the least eigenvalue of `L(w)` on the Specht module `V_μ` of `S_n`, and `gap_RW(w)` its least eigenvalue on `V_(n-1,1)`. The Aldous-Caputo conjecture says

    gap_μ(w) ≥ gap_RW(w)    for all partitions μ ≠ (n) and all weights w ≥ 0 on the subsets of [n].

The certificates settle the following shapes. All other shapes of 7 and 8 follow from written arguments in the accompanying paper (hooks, the Caputo-Liggett-Richthammer theorem, size reduction), so together they give the inequality for n = 7 and n = 8. **The conjecture remains open for n ≥ 9.** The certificates prove the inequalities for the listed shapes only; the reduction to these shapes is part of the paper and is not checked by the programs here.

| n | Shape | Degree | Multiplier | Reduced | File | Bytes | Where |
|---|---|---|---|---|---|---|---|
| 7 | (5,2) | 8 | fixed | no | `exact3b_5_2.pkl` | 2,378,786,758 | release v1.0.0, 3 parts |
| 7 | (5,2), alternate | 6 | free | yes | `cert_5_2.json.gz` | 2,879,159 | repository |
| 7 | (4,3) | 6 | fixed | no | `exact3_4_3.pkl` | 12,659,906 | repository |
| 7 | (4,2,1) | 4 | fixed | no | `exact3_4_2_1.pkl` | 39,876,984 | repository |
| 7 | (3,3,1) | 4 | fixed | no | `exact3_3_3_1.pkl` | 3,736,851 | repository |
| 7 | (3,2,2) | 4 | fixed | no | `exact3_3_2_2.pkl` | 3,872,834 | repository |
| 7 | (3,2,1,1) | 4 | fixed | no | `exact3_3_2_1_1.pkl` | 36,738,756 | repository |
| 5 | (2,2,1), graphs | 6 | free | no | `cert_221.json` | 187,420 | repository |
| 6 | (3,2,1), graphs | 6 | free | no | `cert_321.json.gz` | 2,685,436 | repository |
| 7 | (3,3,1), graphs | 6 | free | no | `cert_331.json.gz` | 5,347,687 | repository |
| 8 | (4,4) | 8 | fixed | no | `exact3b_4_4.pkl` | 240,283,998 | release v1.0.0 |
| 8 | (4,4), alternate | 6 | free | yes | `cert_4_4.json.gz` | 1,074,082 | repository |
| 8 | (4,2,2) | 4 | free | no | `ycert_4_2_2.pkl` | 73,927,025 | repository |
| 8 | (4,3,1) | 4 | free | no | `ycert_4_3_1.pkl` | 320,396,514 | release v1.0.0 |
| 8 | (4,2,1,1) | 4 | fixed | yes: size 4 follows from size 3 | `rcert_4_2_1_1.pkl` | 999,465,755 | release v1.0.0 |
| 8 | (5,2,1) | 4 | free | no | `cert_5_2_1.json.gz` | 15,639,112 | repository |
| 8 | (5,2,1) | 4 | free | no | `ycert_5_2_1.pkl` | 236,655,811 | release v1.0.0 |
| 8 | (6,2) | 6 | free | yes: size 3 follows from size 2 | `certs_62.json.gz` | 22,840,920 | repository |
| 8 | (5,3) | 6 | free | yes: sizes 3 and 5 follow from sizes 2 and 4 | `cert_5_3.npz` | 324,837,883 | release v1.0.0 |

- **n = 7:** six certificates.
- **n = 8:** ten certificates. Three of them, for the graph inequality `λ_min(L(G), V_ν) ≥ 2 gap_RW(G)` with ν = (2,2,1), (3,2,1), (3,3,1), cover all shapes with first row 3. For (5,2,1) there is a second certificate with different data and a different verifier.
- *Fixed multiplier*: the certificate uses `|x|^(2d-2) x`. *Free multiplier*: it contains its own equivariant polynomial map `y(x)`. *Reduced*: some set sizes are omitted because they follow from the others by an operator inequality, which the verifier also checks.

`MANIFEST.json` and `MANIFEST.csv` list for every file the size, SHA-256 value, verifiers, times, logs and origin.

## Verify

Python 3.12 is needed. The scripts create an environment with the exact versions in `scripts/requirements.lock`.

```
git clone https://github.com/HABAI182/aldous-caputo-certificates
cd aldous-caputo-certificates
sh scripts/reproduce.sh                      # Linux, macOS: quick group, a few minutes
.\scripts\reproduce.ps1                      # Windows, the same
sh scripts/reproduce.sh --group standard     # everything except the two longest certificates
sh scripts/reproduce.sh --group all          # everything; downloads 4.5 GB
sh scripts/reproduce.sh --only n7_52         # single jobs; --list shows the names
sh scripts/reproduce.sh --group parts        # the two longest checks in ten parts, for several computers
```

The script downloads missing large files, compares every SHA-256 value, reads pickle files without executing them, runs the verifiers and writes `run_logs/summary.json`. A job counts as passed only if the expected verdict line appears. Measured times and memory are in `reports/verification_times.md`.

**Large files by hand.** They are assets of [release v1.0.0](https://github.com/HABAI182/aldous-caputo-certificates/releases/tag/v1.0.0). The file for (5,2) is larger than the 2 GiB limit and comes in three parts:

```
gh release download v1.0.0 -R HABAI182/aldous-caputo-certificates -D certificates/large
cd certificates/large
cat exact3b_5_2.pkl.part0 exact3b_5_2.pkl.part1 exact3b_5_2.pkl.part2 > exact3b_5_2.pkl
sha256sum -c ../../SHA256SUMS.release
```

On Windows join the parts in `cmd` with `copy /b exact3b_5_2.pkl.part0+exact3b_5_2.pkl.part1+exact3b_5_2.pkl.part2 exact3b_5_2.pkl`. Do not use `cat` with `>` in Windows PowerShell, which damages binary files.

**Pickle files.** Loading a pickle can execute code. `scripts/scan_pickle.py` lists what a file would import without loading it; the files here refer only to `fractions.Fraction`, NumPy arrays and one empty class. Compare the SHA-256 value first in any case.

## What the verifiers do

| Certificates | Exact verifier | Second method |
|---|---|---|
| n = 7 | `verify_det2.py` | `own_verify2.py`: exact evaluation at random integer points, three for each file and one for (5,2); no shared code; takes the module matrices from the file unchecked |
| (2,2,1) | `verify_221.py` | `check_221_points.py`: exact evaluation at random integer points; no shared code |
| (3,2,1), (3,3,1), graphs | `verify_blocks.py` | `modcheck.py`: identities modulo a prime on a full orbit; no shared code; Gram positivity in floating point |
| (4,4) | `verify_det2.py` | `verify3.py`: random integer points; shares helper functions |
| (4,2,2), (4,3,1) | `verify_y.py`, `verify_y_fast.py` | `verify_y2.py`: random integer points |
| (4,2,1,1) | `verify_r.py` | `verify_r2.py`: random integer points |
| (5,2,1), first file | `verify_521.py` | `crosscheck_521.py`: group average modulo a prime; reads the coefficients from the verifier |
| (5,2,1), second file | `verify_y_fast.py` | `verify_y2.py` |
| (6,2) | `verify62.py` | `verify62b.py`: random points modulo two primes |
| (5,3) | `verify53.py` | `verify53b.py`: random points modulo a prime; imports three helpers from `verify53.py` |

An exact verifier decides every step by a finite computation: relations and characters of the module, positive definiteness of all Gram matrices, equivariance, and the polynomial identities. Where the identities are tested at points, the verifier also proves that the points determine an invariant form of that degree. The second methods are probabilistic for the identities.

The generators are not included. The verifiers are unchanged copies of the project files (`verify_221.py`, `tamper_221.py` and `tamper_321.py` were renamed), with four small additions: `paths.py` (memory guard, no mathematics), `verify53_portable.py` (`verify53.py` with a memory reading and memory guard that also work on Linux), `verify_blocks_win.py` (`verify_blocks.py` with the process start method `spawn`), and `check_221_points.py` (new).

Random seeds are fixed in the programs or in `scripts/jobs.json`. In the exact verifiers they only choose points; a bad choice leads to a rejection, not to a wrong acceptance.

## Layout

| Path | Content |
|---|---|
| `certificates/` | certificates below 100 MB; `certificates/large/` is filled by the download |
| `verifiers/` | verification programs and programs that alter certificates |
| `scripts/` | one-click scripts, job list, pinned versions, pickle scanner |
| `reports/` | failure counts, limitations, measured times, raw logs |
| `MANIFEST.json`, `MANIFEST.csv` | inventory |
| `SHA256SUMS`, `SHA256SUMS.release` | checksums of the repository files and of the release assets |

## Reports

- `reports/failure_report.md`: rejected altered copies, failed and stopped runs, the damaged and restored (5,2) file.
- `reports/limitations.md`: what is not covered.

## Terms

No licence has been chosen yet. Until one is added, the files are available for reading and for running the verification; other uses need permission of the repository owner.

## Methods

The certificates and programs were developed with the help of AI systems.
