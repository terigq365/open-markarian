"""The finder's joining step (HDBSCAN cluster_selection_epsilon = 30 pc) on made-up stars.

The validation skies never reached this step, and it crashes with NumPy >= 2.4 and scikit-learn 1.10.0
(DECISIONS.md, 2026-12-29 and 2026-12-30). Frozen settings are imported from src/phase0_groups.py, not copied.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from phase0_groups import _run_prob  # noqa: E402


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("gap, joined", [(25, True), (100, False)])
def test_close_clumps_are_joined_and_distant_ones_are_not(gap, joined, seed):
    r = np.random.default_rng(seed)
    bg = r.uniform(-1000, 1000, (1500, 5))
    a, b = r.normal(0, 3, (60, 5)), r.normal(0, 3, (60, 5))
    b[:, 0] += gap
    lab, _ = _run_prob(np.r_[bg, a, b])
    main = []
    for part in (lab[1500:1560], lab[1560:]):
        v, n = np.unique(part[part >= 0], return_counts=True)
        assert n.max() >= 54  # at least 90% of each clump is in one group
        main.append(v[n.argmax()])
    assert (main[0] == main[1]) == joined
