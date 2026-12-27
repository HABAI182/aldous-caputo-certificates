# Reproducing the bounds with a smaller download

The two ZIP assets on the [v1.1.0 release](https://github.com/HABAI182/aldous-caputo-certificates/releases/tag/v1.1.0) are data distributions. Use Python 3.12.10 and a clean directory. Check the outer SHA-256 values before extracting. Use only the official files in an isolated environment. The restored legacy files include Python pickles, which can execute code when loaded. The restoration step itself does not load a pickle.

## Main package

Extract aldous-caputo-core-v1.1.0.zip. It contains all the verifiers, dependency pins and one certificate for each of 16 distinct bounds, including the three graph inequalities with a factor 2. The graph inequality on (3,3,1) and the hypergraph inequality on (3,3,1) have different statements. The reduction to the listed bounds is a separate argument in the paper.

    python -m venv env
    # Activate env in your shell, then run
    python -m pip install -r scripts/requirements.lock
    python scripts/restore.py --verify

For a short initial check use the following command instead of the last line:

    python scripts/reproduce.py --group compact --no-download

The short check takes the two new JSON files through two exact verifiers, two modular cross-checks and two deliberate corruptions. The full check takes substantially longer. To restore and hash all files without running the verifiers, omit --verify. Summary and individual verification logs are saved in run_logs. The full check requires several GB of working memory. Allow at least 7 GB free disk for the extracted data and environment, more if storing temporary files or keeping duplicates. The previous Python scripts and frozen dependencies are retained. On Windows use a local NTFS volume. The unpacker uses a rename on Windows and hard links on Unix to publish verified files without overwriting an existing file.

## All versions

Extract aldous-caputo-alternates-v1.1.0.zip into the same directory to add the historical (5,2), (4,4) and the other (5,2,1) certificate. Run:

    python scripts/restore.py --all --verify

This reconstructs all 19 files, including every file from v1.0.0. The original 17 files total 4,717,939,650 bytes. The two new files add 3,953,241 bytes. The compact main payload is 391,793,849 bytes, and the optional payload is 171,884,833 bytes before ZIP metadata and scripts. For independent hash comparison see MANIFEST.json and scripts/distribution.json. No downloads are made by the restore command. The GitHub-generated source archive is a separate distribution and uses the original release URLs for large files.

## Why the size changes

| Target | Original bytes | Compact bytes | Change |
|---|---:|---:|---|
| (5,2), n=7 | 2,378,786,758 | 2,879,159 | New degree-six proof |
| (4,4), n=8 | 240,283,998 | 1,074,082 | New degree-six proof |
| (4,2,1,1), n=8 | 999,465,755 | 192,664,054 | Byte-exact encoding |
| (4,3,1), n=8 | 320,396,514 | 62,116,414 | Byte-exact encoding |
| (5,3), n=8 | 324,837,883 | 60,262,556 | Byte-exact encoding |

The two smaller proofs use an equivariant quintic multiplier y with strictly positive pairing with every nonzero x. For a least eigenvector x of the reduced weighted operator, the edge identities give lambda times the pairing at least the trace of S times the random walk operator. The latter is at least the random walk gap times the trace of S, which dominates that gap times the pairing. The checked triple identity removes size 3 on both representations. Sizes above the first row are treated by the size reduction lemma. The retained sizes are {2,4,5} and {2,4}. A free multiplier works here because the eigenvector is taken after the size reduction. A degree lower bound for the fixed-multiplier definition alone does not exclude this construction.

AC01 stores a dictionary of symmetric Gram entries. Each positive common scale is stored once. For each upper-triangle entry the dictionary stores a signed reduced numerator and either the reduced denominator or its cofactor in the scale. AC02 emits the numerator and denominator separately for files storing fractions. A recipe interleaves references to these integers with XZ-compressed literal runs, preserving every byte of the original framing and structure. The NPZ file uses the literal stream alone. The decoder checks both the packed digest and the digest and size of the canonical output. Only use trusted archive metadata. Byte-exact packing reduces storage and transfer while leaving the subsequent arithmetic unchanged.

## Evidence and limitations

The Windows rerun of the two new proofs took 16.6 and 13.4 seconds respectively. Both modular programs passed at 24 points for each of two primes. A separate deliberate change to a size-4 Gram matrix was rejected by each deterministic verifier, with 36 and 40 nonzero residuals respectively. The modular tests cover identities at samples. They do not certify positive definiteness. The two compact verifiers share code lineage. No claim of independent human review or a Lean proof of the full finite cases is made. See reports/verification_times.md and reports/limitations.md in the Git repository for the scope of the historical checks.
