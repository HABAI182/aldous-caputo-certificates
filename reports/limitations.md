# Known limitations

1. **Scope.** The programs check the listed shapes only. The reduction of all shapes of n = 7 and n = 8 to these, and the step from the identities to the inequality, are written proofs in the paper. Nothing is claimed for n ≥ 9.
2. **Trust base.** Python, NumPy, python-flint (FLINT) and the verifier sources. `verify_y_fast.py` and `verify_r.py` also use Numba. The certificates are not formalised in a proof assistant.
3. **Double precision inside exact verifiers.** `verify53.py`, `verify_y_fast.py` and `verify_r.py` use double-precision products of integers that are small enough to be exact. The numbers of primes come from floating-point upper bounds with a safety margin, and `verify53.py` compares row sums with small safety factors. No formal error analysis of these margins was written.
4. **Second methods.** They are probabilistic for the identities. `modcheck.py` tests positive definiteness in floating point. The table in `README.md` names shared code. All programs were written in the same project.
5. **Second checkers without an altered-copy test:** `verify62b.py`, `crosscheck_521.py`, `verify53b.py`.
6. **The computer.** The recorded project runs used one computer without error-correcting memory. Its system log contains 12 crashes between October 16 and December 25, 2026. Some production runs overlapped in time. Runs on other machines are listed in `verification_times.md`.
7. **Records without raw logs.** Two altered copies of (4,3,1), its second check, and six altered copies of the first (5,2,1) file are known only from project reports. The archive contains jobs that repeat the check and controls for (4,3,1).
8. **(4,3,1).** Its original exact verification consists of two partial runs, which together cover all steps. The job `n8_431` does everything in one run.
9. **Pickle format.** Eleven of the 17 certificate files are Python pickles. See the warning in `README.md`.
10. **Logs.** Files in `reports/logs/` were converted to UTF-8 and otherwise not changed. They contain local paths of the project computer. The lists of programs in some logs name files that are not archived.
