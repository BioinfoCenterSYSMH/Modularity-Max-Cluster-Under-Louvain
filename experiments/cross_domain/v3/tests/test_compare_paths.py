"""Test normalization, endpoint ownership, canonical labels and failure evidence."""
from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import compare_paths as cp


def test_input_hashes_and_vertex_table(tmp_path, monkeypatch):
    monkeypatch.setattr(cp, "CACHE", tmp_path)
    key = "tiny_k2"
    case = tmp_path / key
    case.mkdir()
    ids = np.arange(5)
    g, nn, stats = cp.old.build_graph(ids[:, None], ids, 2)
    cp.sparse.save_npz(case / "snn.npz", g)
    np.save(case / "neighbors.npy", nn)
    vertices = case / "vertices.csv"
    cp.save(cp.pd.DataFrame(dict(position=ids, original_index=ids, sample_id=ids)), vertices)
    spec = dict(graph=stats, dataset="tiny", k=2, seed=0,
                artifacts={"vertices.csv": cp.old.file_hash(vertices)})
    assert cp._inputs(key, case, case, spec, spec)["status"] == "PASS"
    np.save(case / "neighbors.npy", nn[:, ::-1])
    assert cp._inputs(key, case, case, spec, spec)["status"] == "FAIL"


def test_first_appearance_and_order():
    x = cp.canonical(np.array([100, 2, 2, 35, 100]))
    y = cp.canonical(np.array([-3, 1, 1, 7, -3]))
    np.testing.assert_array_equal(x, [0, 1, 1, 2, 0])
    np.testing.assert_array_equal(x, y)
    assert not np.array_equal(x, cp.canonical(np.array([100, 2, 35, 2, 100])))


def test_isolated_point_and_window_cut():
    a, b = F(45, 17), F(6)
    raw = [(F(0), a, True, False, "A"), (a, a, True, True, "B"),
           (a, b, False, False, "A"), (b, None, True, False, "C")]
    run = cp._normalize(list(reversed(raw)))
    assert run == raw and len(cp._group(run)["A"]) == 2
    cut = cp._normalize(cp._clip(run), b)
    assert cut[-1] == (b, b, True, True, "C")
    assert cp._normalize(cp._clip(run, a), a)[-1] == raw[1]
    assert cp._normalize(cp._clip(run, F(1)), F(1)) == [(F(0), F(1), True, True, "A")]


def test_internal_split_and_boundary():
    a = F(1, 3)
    merged = [(F(0), None, True, False, "A")]
    pieces = [(F(0), a, True, False, "A"), (a, None, True, False, "A")]
    assert cp._normalize(pieces) == merged
    assert cp._witness(merged, cp._normalize(pieces)) is None
    point = [(F(0), a, True, False, "A"), (a, a, True, True, "B"),
             (a, None, False, False, "A")]
    assert cp._witness(merged, point)["test_resolution"] == str(a)
    with pytest.raises(ValueError, match="gap"):
        cp._normalize([point[0], point[2]])
    with pytest.raises(ValueError, match="Conflicting"):
        cp._normalize([point[0], point[1], pieces[1]])


def test_float_indistinguishable_endpoints():
    a = F(1)
    b = a + F(1, 10**100)
    assert float(a) == float(b)
    left = [(F(0), a, True, True, "A"), (a, None, False, False, "B")]
    right = [(F(0), b, True, True, "A"), (b, None, False, False, "B")]
    witness = cp._witness(left, right)
    assert a < F(witness["test_resolution"]) < b
    assert witness["location"] == "right of 1"


def test_wrong_member_equal_counts_and_missing_records(tmp_path, monkeypatch):
    monkeypatch.setattr(cp, "CACHE", tmp_path)
    key = "fixture"
    folder = tmp_path / key
    domain = folder / "window"
    domain.mkdir(parents=True)
    scores = "partition,matrix_row,modularity_exact,n_clusters\n"
    old_file = folder / "v2.csv"
    old_file.write_text(scores + "A,0,0,1\nB,1,1/3,2\n")
    np.save(folder / "v2.npy", np.array([[1, 1, 1], [1, 1, 2]]))
    x, ids, by = cp._members(folder / "v2.npy", old_file, 3)
    raw = [(F(0), F(2), True, False, ids["A"]), (F(2), None, True, False, ids["B"])]
    spec = dict(graph=dict(n=3), window=dict(unique=2))
    (domain / "candidates.csv").write_text(scores + "Q,0,2/6,2\nY,1,0,1\n")
    (domain / "intervals.csv").write_text(
        "partition,lower,upper,lower_closed,upper_closed\nQ,2,6,True,True\nY,0,2,True,False\n")
    def compare(z):
        np.save(folder / "window.npy", np.array([z, [0, 0, 0]]))
        return cp._compare_domain(key, "window", (x, ids, by, raw), folder, folder, spec)
    p, q, rows = compare([7, 7, 8])
    assert p["membership_equal"] == 2 and q["reordered"]
    assert all(row["status"] == cp.PASS for row in rows)
    p, q, rows = compare([7, 8, 7])
    assert p["missing"] == p["extra"] == 1 and p["status"] == q["status"] == cp.FAIL
    assert cp.old.read(tmp_path / q["evidence"])["first_difference"]["location"] == "at 2"
    with pytest.raises(FileNotFoundError):
        cp._verified(tmp_path / "missing.csv", "")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        cp._verified(old_file, "incorrect")
