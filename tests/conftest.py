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
