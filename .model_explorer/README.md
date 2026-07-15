# Model explorer config

The interactive model explorer now lives in its own repo,
[`popellab/qsp-model-explorer`](https://github.com/popellab/qsp-model-explorer), so
labmates can point it at their own QSPIO/`qsp_sim` models. This directory holds only the
PDAC model's contract.

- `explorer.toml` — the model contract (binary + build recipe, data-file paths,
  scenarios, curated views). Repo-relative paths, so it holds across branches/worktrees.
- `glossary.json`, `interventions.json` — PDAC-specific UI content referenced by
  `[views]`.

## Run it

Install the tool once into the venv (it depends on `qsp-hpc-tools`, already installed):

```bash
.venv/bin/python -m pip install git+https://github.com/popellab/qsp-model-explorer
```

Then launch it against this checkout (or any branch/worktree):

```bash
.venv/bin/qsp-model-explorer --repo .          # serve this checkout
# or:  .venv/bin/python -m qsp_model_explorer.server --repo /path/to/other/worktree
```

Open http://localhost:8765/.
