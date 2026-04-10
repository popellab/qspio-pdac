"""Content hash for slow test receipt validation.

Computes a hash of files that affect slow test outcomes. Used by both
the receipt generator (scripts/run_slow_tests.sh) and CI verification
(.github/workflows/python-tests.yml) to ensure they agree.
"""

import hashlib
import pathlib

# Dirs/files whose content affects slow test outcomes.
# Changes outside these paths don't require re-running MATLAB.
WATCHED_PATTERNS = [
    "parameters/",
    "calibration_targets/",
    "tests/",
    "core/",
    "scripts/immune_oncology_model_PDAC.m",
    "scripts/evolve_to_diagnosis.m",
    "scenarios/",
]

# Artifacts that vary between environments (caches, bytecode, sim outputs).
_SKIP_SUBSTRINGS = {"__pycache__", ".pyc", ".pyo", ".pytest_cache", ".sim_outputs"}


def content_hash(repo_root: pathlib.Path | str = ".") -> str:
    """Hash watched git-tracked files, returning a 16-char hex digest."""
    import subprocess

    root = pathlib.Path(repo_root)
    h = hashlib.sha256()

    # Only hash files that are tracked by git — avoids local-only PDFs,
    # caches, node_modules, build artifacts, etc.
    tracked = set(
        subprocess.check_output(
            ["git", "ls-files"], cwd=root, text=True
        ).strip().split("\n")
    )

    files: list[pathlib.Path] = []
    for pat in WATCHED_PATTERNS:
        p = root / pat
        if p.is_dir():
            files.extend(p.rglob("*"))
        elif p.is_file():
            files.append(p)

    for f in sorted(set(files)):
        if not f.is_file():
            continue
        rel = str(f.relative_to(root))
        if rel not in tracked:
            continue
        if ".slow_test_receipt" in f.name:
            continue
        h.update(rel.encode())
        h.update(f.read_bytes())

    return h.hexdigest()[:16]