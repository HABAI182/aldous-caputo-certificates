# Runs of the archived programs

Every row was started by `scripts/reproduce.py` from the files of this archive. `-` means that the job was not run there.
Peak memory is the largest single process up to that job in the same group; `verify_blocks` and `modcheck` use several processes.

- Windows: `{"python": "3.12.10", "system": "Windows-11-10.0.26300-SP0", "machine": "AMD64", "cpus": 32, "numpy": "2.5.5", "scipy": "1.18.1", "python-flint": "0.9.0", "numba": "0.68.1"}`
- GitHub-hosted Linux: `{"python": "3.12.10", "system": "Linux-7.0.0-1020-azure-x86_64-with-glibc2.39", "machine": "x86_64", "cpus": 4, "numpy": "2.5.5", "scipy": "1.18.1", "python-flint": "0.9.0", "numba": "0.68.1"}`

| Job | Kind | Certificate | Windows, s | GitHub Linux, s | Peak memory on Linux, GiB |
|---|---|---|---|---|---|
| `n7_322` | exact | `exact3_3_2_2.pkl` | 3.8 | 2.8 | 0.1 |
| `n7_331` | exact | `exact3_3_3_1.pkl` | 3.8 | 2.3 | 0.1 |
| `n7_43` | exact | `exact3_4_3.pkl` | 22.1 | 15.8 | 0.16 |
| `n7_421` | exact | `exact3_4_2_1.pkl` | 86.8 | 49.8 | 0.33 |
| `n7_3211` | exact | `exact3_3_2_1_1.pkl` | 91.1 | 51.7 | 0.33 |
| `n7_52` | exact | `exact3b_5_2.pkl` | - | 1810.8 | - |
| `n7_322_second` | random | `exact3_3_2_2.pkl` | 2.2 | 1.6 | 0.16 |
| `n7_331_second` | random | `exact3_3_3_1.pkl` | 1.7 | 1.2 | 0.16 |
| `n7_43_second` | random | `exact3_4_3.pkl` | 5.9 | 4.9 | 0.16 |
| `n7_421_second` | random | `exact3_4_2_1.pkl` | 12.3 | 8.3 | 0.33 |
| `n7_3211_second` | random | `exact3_3_2_1_1.pkl` | 12.4 | 8.4 | 0.33 |
| `n7_52_second` | random | `exact3b_5_2.pkl` | - | 85.7 | 2.58 |
| `mu3_221` | exact | `cert_221.json` | 0.8 | 0.7 | 0.16 |
| `mu3_321` | exact | `cert_321.json.gz` | - | 83.2 | 1.01 |
| `mu3_331` | exact | `cert_331.json.gz` | - | 1022.5 | 3.84 |
| `n8_44` | exact | `exact3b_4_4.pkl` | - | 419.4 | 0.88 |
| `n8_44_second` | random | `exact3b_4_4.pkl` | - | 77.3 | 0.87 |
| `n8_422` | exact | `ycert_4_2_2.pkl` | 436.1 | 364.3 | 0.47 |
| `n8_422_second` | random | `ycert_4_2_2.pkl` | 19.9 | 12.6 | 0.32 |
| `n8_431` | exact | `ycert_4_3_1.pkl` | - | 812.4 | 1.92 |
| `n8_431_second` | random | `ycert_4_3_1.pkl` | - | 42.9 | 0.95 |
| `n8_4211` | exact | `rcert_4_2_1_1.pkl` | - | - | - |
| `n8_4211_second` | random | `rcert_4_2_1_1.pkl` | - | 78.9 | 2.71 |
| `n8_521_json` | exact | `cert_5_2_1.json.gz` | 212.5 | 182.7 | 2.45 |
| `n8_521_json_second` | random | `cert_5_2_1.json.gz` | 128.7 | 92.0 | 2.45 |
| `n8_521_pkl` | exact | `ycert_5_2_1.pkl` | - | 648.2 | 1.58 |
| `n8_521_pkl_second` | random | `ycert_5_2_1.pkl` | - | 35.5 | 1.58 |
| `n8_62` | exact | `certs_62.json.gz` | 261.8 | 270.1 | 0.29 |
| `n8_62_second` | random | `certs_62.json.gz` | 3.3 | 1.8 | 0.32 |
| `n8_53` | exact | `cert_5_3.npz` | - | 540.0 | 4.09 |
| `n8_53_second` | random | `cert_5_3.npz` | - | 45.6 | 4.09 |
| `ctl_221` | control | `cert_221.json` | 4.8 | 2.6 | 0.32 |
| `ctl_331_G` | control | `exact3_3_3_1.pkl` | 3.6 | 2.3 | 0.32 |
| `ctl_331_B` | control | `exact3_3_3_1.pkl` | 1.3 | 0.6 | 0.32 |
| `ctl_331_C` | control | `exact3_3_3_1.pkl` | 0.6 | 0.3 | 0.32 |
| `ctl_422_second` | control | `ycert_4_2_2.pkl` | 4.2 | 2.6 | 0.32 |
| `mu3_221_second` | random | `cert_221.json` | 2.4 | 2.2 | 0.32 |
| `mu3_321_second` | random | `cert_321.json.gz` | 3.4 | 1.1 | 0.32 |
| `mu3_331_second` | random | `cert_331.json.gz` | - | 12.6 | 0.91 |
| `ctl_221_second` | control | `cert_221.json` | 0.2 | 0.1 | 0.32 |
| `ctl_321` | control | `cert_321.json.gz` | - | 723.1 | 1.0 |
| `ctl_321_second` | control | `cert_321.json.gz` | 3.4 | 1.1 | 0.32 |
| `ctl_mu3_331_gram` | control | `cert_331.json.gz` | - | 12.6 | 0.91 |
| `ctl_mu3_331_y` | control | `cert_331.json.gz` | - | 12.6 | 0.91 |
| `ctl_44_second` | control | `exact3b_4_4.pkl` | - | 58.7 | 0.87 |
| `ctl_431_G` | control | `ycert_4_3_1.pkl` | - | 40.4 | 1.24 |
| `ctl_431_Y` | control | `ycert_4_3_1.pkl` | - | 40.7 | 1.24 |
| `ctl_431_second` | control | `ycert_4_3_1.pkl` | - | 11.0 | 1.24 |
| `n7_52_part1` | part | `exact3b_5_2.pkl` | - | 633.6 | 2.68 |
| `n7_52_part2` | part | `exact3b_5_2.pkl` | - | 1457.6 | - |
| `n7_52_part3` | part | `exact3b_5_2.pkl` | - | 1382.9 | - |
| `n7_52_part4` | part | `exact3b_5_2.pkl` | - | 739.2 | 2.78 |
| `n8_4211_struct` | part | `rcert_4_2_1_1.pkl` | - | 86.2 | 2.83 |
| `n8_4211_T2` | part | `rcert_4_2_1_1.pkl` | - | 743.4 | 4.3 |
| `n8_4211_3_0` | part | `rcert_4_2_1_1.pkl` | - | 953.0 | - |
| `n8_4211_3_1` | part | `rcert_4_2_1_1.pkl` | - | 1004.4 | - |
| `n8_4211_3_2` | part | `rcert_4_2_1_1.pkl` | - | 1006.9 | - |
| `n8_4211_3_3` | part | `rcert_4_2_1_1.pkl` | - | 909.8 | 4.24 |
| `n7_52_compact` | exact | `cert_5_2.json.gz` | 16.6 | - | - |
| `n7_52_compact_second` | random | `cert_5_2.json.gz` | 0.9 | - | - |
| `ctl_52_compact` | control | `cert_5_2.json.gz` | 8.8 | - | - |
| `n8_44_compact` | exact | `cert_4_4.json.gz` | 13.4 | - | - |
| `n8_44_compact_second` | random | `cert_4_4.json.gz` | 0.9 | - | - |
| `ctl_44_compact` | control | `cert_4_4.json.gz` | 8.5 | - | - |

Later Linux results: [full jobs](https://github.com/HABAI182/aldous-caputo-certificates/actions/runs/52096456403) and [all ten parts](https://github.com/HABAI182/aldous-caputo-certificates/actions/runs/52097075852). A missing peak memory value means no measurement was copied here. The six compact Windows jobs are in [summary.json](logs/compact_windows/summary.json).
