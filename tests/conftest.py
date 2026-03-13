"""Shared pytest fixtures for qspio-pdac tests."""

import pytest
from pathlib import Path
import tempfile


@pytest.fixture(scope="session", autouse=True)
def sync_priors_from_submodel_targets():
    """Merge curated submodel-target YAMLs into pdac_priors.csv once per test session."""
    from metadata.yaml_to_prior import sync_submodel_priors
    sync_submodel_priors(verbose=False)


@pytest.fixture
def tmp_dir():
    """Create a temporary directory for test files."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)
