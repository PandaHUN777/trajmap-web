# Provenance

Copied verbatim from `trajmap-web@193.198.195.237:~/TrajMap` on 5 December 2026.
The five files below were not edited.

| File | SHA256 |
|---|---|
| `TM_CORE.py` | `e0704f125f69d0cd6c34228baf0bffe6341d1461866770c46b33f4d1af80e2e9` |
| `testground.py` | `f71975ce8a6015469214372fa184b5757c6d421262f23748b4da090ddc9dc38b` |
| `pyproject.toml` | `3f1760e49a2f7f0e1e315ed1f321e4910d08fd99cd94c0633133a4c4a144c45c` |
| `uv.lock` | `cf512fbb5f1297ebc707abb0841a4665a792e71eed4970153e7bdaa18fe4c7c4` |
| `.python-version` | `7b55f8e67b5623c4bef3fa691288da9437d79d3aba156de48d481db32ac7d16d` |

`test_data/` and `test_outputs/` are intentionally absent. They stay on the server and in the local drop.

Run from this directory:

```bash
uv sync
uv run python testground.py
```

Manual run on 5 December 2026, in a new directory `~/pin-run` on the same server, not in `~/TrajMap`. `uv` is not installed on the Windows machine used for the pin. `testground.py` exited 0 in about 8 minutes. All nine CSV outputs matched the files left in `~/TrajMap/test_outputs` on 27 November 2026, including `protein-test.csv`. The PNG files were created. They were not compared byte for byte.

Known behaviour, left unchanged:

- `traj2pdb2csv` always writes `./traj2pdb_output.pdb` in the working directory.
- `shift2graph` calls `set_ylim` with only the lower bound.
- `protein_or_dna` is compared with `"dna"`, so `"DNA"` does not select the DNA branch.
