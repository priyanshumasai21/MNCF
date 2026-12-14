import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


@pytest.fixture(scope="session")
def synthetic_root(tmp_path_factory):
    from src.synthetic import write_synthetic_dataset

    root = tmp_path_factory.mktemp("synthetic")
    write_synthetic_dataset(root, seed=0)
    return root


@pytest.fixture(scope="session")
def samples(synthetic_root):
    from src.data_loader import load_all_samples

    return load_all_samples(synthetic_root)


@pytest.fixture(scope="session")
def gt_root(tmp_path_factory):
    """Phantoms whose stage metadata is wrong by known amounts (ground_truth.json)."""
    from src.synthetic import write_synthetic_dataset

    root = tmp_path_factory.mktemp("synthetic_gt")
    write_synthetic_dataset(root, seed=0, inject_errors=True)
    return root


@pytest.fixture(scope="session")
def results(gt_root):
    """Full pipeline output for every phantom (run once per test session)."""
    import warnings

    from src.data_loader import load_all_samples
    from src.pipeline import run_sample

    warnings.filterwarnings("ignore", category=RuntimeWarning)
    return {k: run_sample(s) for k, s in load_all_samples(gt_root).items()}
