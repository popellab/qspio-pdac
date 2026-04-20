#!/usr/bin/env python
"""Generate per-cell JSON configs from grid.yaml for the NPE sweep driver."""
import itertools
import json
from pathlib import Path

import yaml


def _short_k(n: int) -> str:
    if n >= 1000 and n % 1000 == 0:
        return f"{n // 1000}k"
    return str(n)


def main() -> None:
    root = Path(__file__).parent
    grid = yaml.safe_load((root / "grid.yaml").read_text())
    fixed = grid["fixed"]
    axes = grid["axes"]

    configs_dir = root / "configs"
    configs_dir.mkdir(exist_ok=True)

    keys = list(axes.keys())
    written = []
    for values in itertools.product(*(axes[k] for k in keys)):
        cell = dict(zip(keys, values))
        tag = (
            f"h{cell['hidden_features']}"
            f"_t{cell['num_transforms']}"
            f"_s{_short_k(cell['n_train_subsample'])}"
        )
        payload = {**fixed, **cell}
        (configs_dir / f"{tag}.json").write_text(json.dumps(payload, indent=2) + "\n")
        written.append(tag)

    tags_txt = "\n".join(written) + "\n"
    (configs_dir / "_tags.txt").write_text(tags_txt)
    print(f"Wrote {len(written)} configs + _tags.txt to {configs_dir}/")


if __name__ == "__main__":
    main()
