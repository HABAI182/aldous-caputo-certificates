# Failures, rejected copies and stopped runs

Counts marked [log] were read from the raw logs in `reports/logs/` by a program and are also in `reports/counts.json`. Counts marked [record] come from project reports without a raw log. **EXACT** means integer or rational arithmetic, or modular arithmetic with a proved bound. **PROBABILISTIC** means exact or modular arithmetic at random points. **FLOAT** means double precision; no theorem rests on it.

## 1. Totals

| Item | Count | Kind |
|---|---|---|
| Altered copies of the archived certificates that were rejected | 69 [log] | EXACT 65, PROBABILISTIC 4 |
| Altered copies that were wrongly accepted | 0 [log] | |
| Altered copies with a rejection on record but no raw log | 8 [record] | (4,3,1): 2; (5,2,1) first file: 6 |
| Unaltered comparison runs that passed | 2 [log] | EXACT |
| Comparison runs that ended without a verdict | 1 [log] | program error, see section 3 |
| Files damaged by accident | 1, detected and restored | see section 4 |
| Production jobs that ran into an outer time limit | 2 [record] | see section 3 |
| Final verification runs that timed out | 0 | |
| Unresolved boxes | not applicable | no method here subdivides a domain into boxes |

## 2. Rejected altered copies

| Certificate | Rejected | By the exact verifier | By the second checker | Log folder |
|---|---|---|---|---|
| n = 7: (3,3,1), (4,3) | 3 | 2 | 1 | `n7` |
| (2,2,1), graphs | 9 | 9 | 0 | `mu3_221` |
| (3,2,1), graphs | 9 | 9 | 0 | `mu3_321` |
| (3,3,1), graphs | 0 | 0 | 0 | none were made before this archive |
| (4,4) | 3 | 3 | 0 | `n8_44` |
| (4,2,2) | 9 | 8 | 1 | `n8_422` |
| (4,3,1) | 0 [log], 2 [record] | | | no raw log |
| (4,2,1,1) | 8 | 7 | 1 | `n8_4211` |
| (5,2,1), first file | 0 [log], 6 [record] | | | no raw log |
| (5,2,1), second file | 12 | 11 | 1 | `n8_521_pkl` |
| (6,2) | 9 | 9 | 0 | `n8_62` |
| (5,3) | 7 | 7 | 0 | `n8_53` |
| **Sum [log]** | **69** | **65** | **4** | |

- The alterations change one Gram entry (typically by the factor 1 + 1e-9), one tensor entry, one multiplier coefficient, one constant or one label. Most were made in memory after loading, so those logs show the hash of the unaltered file.
- No altered copy of (5,2), (4,2,1), (3,2,2) or (3,2,1,1) was made for these counts. They use the same verifier as (3,3,1) and (4,3).
- For (5,3) a change of relative size 1e-9 need not be rejected, because the certificate has slack and the altered data can still be valid.
- The archive adds controls for the gaps: `ctl_mu3_331_gram`, `ctl_mu3_331_y`, `ctl_431_G`, `ctl_431_Y`, `ctl_431_second`, `ctl_44_second`, `ctl_221_second`, `ctl_321_second`. Their results are in `verification_times.md` and are not part of the 69.

**Tests of the point sets.** `failures/step4_controls.txt`: four deliberately bad point sets, two for each of (3,3,1) and (4,3), were rejected (EXACT). The same log shows that the rank test alone accepts a wrong group action. The first version of the verifier had this error. It was corrected before the runs recorded here, and the later verifiers test the invariance directly.

## 3. Failed and stopped runs

| What | Outcome | Effect |
|---|---|---|
| (5,3), first rounding, file `5b9eed82...` | rejected in the last step, `failures/verify53_ident_REJECTED_first_rounding.txt` (EXACT) | candidate discarded |
| (5,3), structure run | stopped because the chosen primes did not cover its own bound, `failures/verify53_struct_modulus_bound_refusal.txt` | number of primes is now taken from the bound |
| (6,2), intermediate file with three identities not yet exact | identity 6 rejected at 40 of 40 points, `failures/mock_reject6.txt` (EXACT) | expected |
| (4,2,1,1), intermediate file | rejected by both programs, `failures/mock_2.txt`, `failures/mock_second.txt` | expected |
| (6,2), first point test | reported a violation because it asked for S > 0 where S is singular, `failures/pointcheck62_run1_strict_test.txt` | test corrected |
| (4,4), first construction with floating-point features | exact system singular, `failures/direct_44_d4.txt` | replaced by a construction with integer features |
| (4,2,1,1), comparison run on a very small slice | `IndexError`, no verdict, `n8_4211/control_4211_none_same_slices.txt` | the complete runs cover all points |
| (4,3,1), first complete run | its parent job ended before the residuals for k = 4 | these were computed in a second run |
| Job for (4,2,1,1) | outer limit of 3600 s reached; its verification process continued and ended with the verdict | none |
| Job for the remaining n = 8 shapes | outer limit of 2400 s reached | the shapes were settled later |
| Two runs of the archive scripts on Windows, `verify_y.py` for (4,2,2) and `verify_521.py` | ended with memory allocation errors while the whole computer was short of memory; no verdict | repeated one at a time, both passed |
| (5,3), first run of the archive script on Linux | stopped by the 3.9 GiB memory guard at 3.92 GiB, after the forms P and T had passed; no verdict | the portable copy now uses the adjustable guard of `paths.py`; repeated and passed |
| (5,3), first numerical run | stopped by the memory guard at 4.46 GiB | repeated with less memory |

**Numerical feasibility tests (FLOAT).** Lines with a decision in the solver logs of the n = 8 work, including repeated constants and trial shapes: 58 feasible, 22 infeasible, 4 undecided. The tests guided the search. Infeasible means that this kind of certificate was not found numerically, not that the inequality fails.

## 4. The damaged (5,2) file

- On December 26, 2026 at 02:19 the stored file had the hash `1456f918...` instead of the recorded `db1ea932...`. Two bits differed, in bytes 18560 and 18572 of one Gram integer. Both verifiers rejected it (`failures/damaged_5_2_*`).
- The intact mirror entry of the symmetric matrix gave the original value. The repaired file has the recorded hash and passed a second complete verification of 1945.9 s (`n7/det2_5_2_restored_clean.txt`, EXACT).
- **New observation, December 27.** The file that had been set aside as damaged now has the correct hash `db1ea932...`, with an unchanged modification time. The computer was restarted on December 26 at 16:08, between the two readings. This fits an error in memory or in the file cache rather than on the disk, but it does not prove it.
- The archived parts were cut from the restored file. Joined again, they give the recorded hash.
