# Runs of the archived programs

Every row was started by `scripts/reproduce.py` from the files of this archive. `-` means that the job was not run there.
Peak memory is the largest single process up to that job in the same group; `verify_blocks` and `modcheck` use several processes.

- Windows: `{"python": "3.12.10", "system": "Windows-11-10.0.26300-SP0", "machine": "AMD64", "cpus": 32, "numpy": "2.5.5", "scipy": "1.18.1", "python-flint": "0.9.0", "numba": "0.68.1"}`
- GitHub-hosted Linux: `null`

| Job | Kind | Certificate | Windows, s | GitHub Linux, s | Peak memory on Linux, GiB |
|---|---|---|---|---|---|
| `n7_322` | exact | `exact3_3_2_2.pkl` | - | - | - |
| `n7_331` | exact | `exact3_3_3_1.pkl` | 3.8 | - | - |
| `n7_43` | exact | `exact3_4_3.pkl` | - | - | - |
| `n7_421` | exact | `exact3_4_2_1.pkl` | 86.8 | - | - |
| `n7_3211` | exact | `exact3_3_2_1_1.pkl` | 91.1 | - | - |
| `n7_52` | exact | `exact3b_5_2.pkl` | - | - | - |
| `n7_322_second` | random | `exact3_3_2_2.pkl` | - | - | - |
| `n7_331_second` | random | `exact3_3_3_1.pkl` | - | - | - |
| `n7_43_second` | random | `exact3_4_3.pkl` | - | - | - |
| `n7_421_second` | random | `exact3_4_2_1.pkl` | 12.3 | - | - |
| `n7_3211_second` | random | `exact3_3_2_1_1.pkl` | 12.4 | - | - |
| `n7_52_second` | random | `exact3b_5_2.pkl` | - | - | - |
| `mu3_221` | exact | `cert_221.json` | - | - | - |
| `mu3_321` | exact | `cert_321.json.gz` | - | - | - |
| `mu3_331` | exact | `cert_331.json.gz` | - | - | - |
| `n8_44` | exact | `exact3b_4_4.pkl` | - | - | - |
| `n8_44_second` | random | `exact3b_4_4.pkl` | - | - | - |
| `n8_422` | exact | `ycert_4_2_2.pkl` | FAILED | - | - |
| `n8_422_second` | random | `ycert_4_2_2.pkl` | - | - | - |
| `n8_431` | exact | `ycert_4_3_1.pkl` | - | - | - |
| `n8_431_second` | random | `ycert_4_3_1.pkl` | - | - | - |
| `n8_4211` | exact | `rcert_4_2_1_1.pkl` | - | - | - |
| `n8_4211_second` | random | `rcert_4_2_1_1.pkl` | - | - | - |
| `n8_521_json` | exact | `cert_5_2_1.json.gz` | FAILED | - | - |
| `n8_521_json_second` | random | `cert_5_2_1.json.gz` | 135.2 | - | - |
| `n8_521_pkl` | exact | `ycert_5_2_1.pkl` | - | - | - |
| `n8_521_pkl_second` | random | `ycert_5_2_1.pkl` | - | - | - |
| `n8_62` | exact | `certs_62.json.gz` | 261.8 | - | - |
| `n8_62_second` | random | `certs_62.json.gz` | - | - | - |
| `n8_53` | exact | `cert_5_3.npz` | - | - | - |
| `n8_53_second` | random | `cert_5_3.npz` | - | - | - |
| `ctl_221` | control | `cert_221.json` | - | - | - |
| `ctl_331_G` | control | `exact3_3_3_1.pkl` | 3.6 | - | - |
| `ctl_331_B` | control | `exact3_3_3_1.pkl` | - | - | - |
| `ctl_331_C` | control | `exact3_3_3_1.pkl` | - | - | - |
| `ctl_422_second` | control | `ycert_4_2_2.pkl` | - | - | - |
| `mu3_221_second` | random | `cert_221.json` | 2.4 | - | - |
| `mu3_321_second` | random | `cert_321.json.gz` | 3.4 | - | - |
| `mu3_331_second` | random | `cert_331.json.gz` | - | - | - |
| `ctl_221_second` | control | `cert_221.json` | 0.2 | - | - |
| `ctl_321` | control | `cert_321.json.gz` | - | - | - |
| `ctl_321_second` | control | `cert_321.json.gz` | 3.4 | - | - |
| `ctl_mu3_331_gram` | control | `cert_331.json.gz` | - | - | - |
| `ctl_mu3_331_y` | control | `cert_331.json.gz` | - | - | - |
| `ctl_44_second` | control | `exact3b_4_4.pkl` | - | - | - |
| `ctl_431_G` | control | `ycert_4_3_1.pkl` | - | - | - |
| `ctl_431_Y` | control | `ycert_4_3_1.pkl` | - | - | - |
| `ctl_431_second` | control | `ycert_4_3_1.pkl` | - | - | - |
