"""Only synthetic paths. No experiment references or native code are imported."""
from fractions import Fraction as F
import csv
import json
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare import PASS, FAIL, NV, load_path, compare, clip


DEFAULT = [(0, 6, True, False, "A"), (6, 6, True, True, "B"),
           (6, 8, False, False, "A"), (8, "Inf", True, False, "C")]
MEMBERS = {"A": [1, 1, 1], "B": [1, 1, 2], "C": [1, 2, 3]}


def fixture(folder, intervals=DEFAULT, members=MEMBERS, q=("0", "1/3", "-1/3"), domain="halfline"):
    folder.mkdir()
    np.save(folder / "members.npy", np.array(list(members.values()), dtype="<i4"))
    with (folder / "candidates.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["partition", "matrix_row", "n_clusters"] + (["modularity_exact"] if q else []))
        for i, (name, z) in enumerate(members.items()):
            writer.writerow([name, i, len(set(z))] + ([q[i]] if q else []))
    with (folder / "intervals.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["lower", "upper", "lower_closed", "upper_closed", "partition", "n_clusters"])
        for row in intervals:
            writer.writerow([*row, len(set(members[row[-1]]))])
    return load_path(folder, 3, domain)


def check(tmp, a, b):
    p, i = compare(a, b, "toy", a.domain, "test", tmp)
    assert json.loads(json.dumps([p, i])) == [p, i]
    assert (tmp / p["detail_file"]).is_file()
    return p, i


def test_renamed_reordered_records_and_disjoint_support(tmp_path):
    a = fixture(tmp_path / "a")
    b = fixture(tmp_path / "b", [(l, u, lc, rc, p.lower()) for l, u, lc, rc, p in reversed(DEFAULT)],
                {"c": [0, 1, 2], "b": [99, 99, 0], "a": [0, 0, 0]}, ("-2/6", "2/6", "0/3"))
    p, i = check(tmp_path, a, b)
    assert p["status"] == p["q_status"] == i["status"] == PASS
    assert p["raw_label_changes"] == p["q_representation_changes"] == p["id_changes"] == 3
    assert p["row_changes"] == 2 and p["membership_equal"] == 3
    assert i["reordered"] and not i["different_splits"]
    assert i["ref_points"] == i["ref_disjoint"] == i["ref_unbounded"] == 1


def test_split_and_singleton_at_six(tmp_path):
    full = fixture(tmp_path / "a")
    window = fixture(tmp_path / "b", [(0, 3, True, False, "A"), (3, 6, True, False, "A"), DEFAULT[1]],
                     {"A": MEMBERS["A"], "B": MEMBERS["B"]}, domain="window")
    p, i = check(tmp_path, clip(full), window)
    assert p["membership_equal"] == 2 and i["matched_sets"] == 2
    assert i["different_splits"] and i["other_points"] == 1
    assert i["ref_segments"] == 2 and i["other_segments"] == 3 and len(full.raw) == 4


def test_same_counts_changed_members(tmp_path):
    a = fixture(tmp_path / "a")
    b = fixture(tmp_path / "b", members={**MEMBERS, "B": [1, 2, 1]})
    p, i = check(tmp_path, a, b)
    assert p["missing"] == p["extra"] == 1 and p["status"] == i["status"] == FAIL
    witness = json.loads((tmp_path / i["evidence"]).read_text())["first_difference"]
    assert witness["location"] == "at 6" and witness["different_positions_zero_based"] == [1, 2]


def test_close_endpoints_and_ownership(tmp_path):
    a = fixture(tmp_path / "a")
    eps = F(1, 10**90)
    b = fixture(tmp_path / "b", [DEFAULT[0], (6, 6+eps, True, True, "B"),
                                 (6+eps, 8, False, False, "A"), DEFAULT[-1]])
    p, i = check(tmp_path, a, b)
    assert p["status"] == PASS and i["status"] == FAIL and i["different_sets"] == 2
    assert i["first_difference"] == "right of 6" and F(i["witness_resolution"]) == 6 + eps/2
    c = fixture(tmp_path / "c", [*DEFAULT[:2], (6, 8, False, True, "A"), (8, "Inf", False, False, "C")])
    _, j = check(tmp_path, a, c)
    assert j["first_difference"] == "at 8" and j["status"] == FAIL
    assert i["evidence"] != j["evidence"] and (tmp_path / i["evidence"]).exists()


@pytest.mark.parametrize("score,status", [(None, NV), (("0", "1/4", "-1/3"), FAIL),
                                          (("0", "1/0", "-1/3"), FAIL)])
def test_exact_q_independent(tmp_path, score, status):
    p, i = check(tmp_path, fixture(tmp_path / "a"), fixture(tmp_path / "b", q=score))
    assert p["q_status"] == status and p["status"] == i["status"] == PASS


@pytest.mark.parametrize("first", [(0, 5, True, False, "A"), (0, 6, True, True, "A"),
                                   (0, 6, False, False, "A")])
def test_bad_coverage(tmp_path, first):
    a = fixture(tmp_path / "a")
    b = fixture(tmp_path / "b", [first, *DEFAULT[1:]])
    p, i = check(tmp_path, a, b)
    assert p["status"] == PASS and i["other_coverage"] == i["status"] == FAIL


def test_absence_and_duplicates(tmp_path):
    a = fixture(tmp_path / "a")
    p, i = check(tmp_path, a, load_path(tmp_path / "absent", 3, "halfline"))
    assert p["status"] == i["status"] == NV
    b = fixture(tmp_path / "b", members={**MEMBERS, "B": [0, 0, 0]})
    assert check(tmp_path, a, b)[0]["status"] == FAIL
