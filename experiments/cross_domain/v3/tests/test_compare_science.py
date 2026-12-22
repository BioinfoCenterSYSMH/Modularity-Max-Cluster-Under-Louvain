"""The comparison must reject changed winners even with identical scalar scores."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import compare_science as cs


def test_exact_and_float_fields():
    fraction = "100000000000000001/100000000000000000"
    for field in ("modularity_exact", "resolution", "longest_width", "ari_exact"):
        assert not cs.same(field, "1", fraction)
        assert cs.same(field, "1/3", "2/6")
    assert not cs.same("exact_value", "1", fraction, "modularity")
    assert cs.same("value", "0", "9e-13", "silhouette")
    assert not cs.same("exact_value", "0", "1e-12", "davies_bouldin")
    assert not cs.same("ari", "0", "1e-14")
    assert not cs.same("search_gap", "0", "6e-16")
    assert not cs.same("silhouette", "", "0.0")
    assert cs.same("intervals", "[0,1/3) | [1/3,Inf)", "[0,Inf)")
    assert not cs.same("intervals", "[0,1/3) | (1/3,Inf)", "[0,Inf)")


def test_ties_and_identifiers():
    a = [dict(k="x", partition="A", sha256="alpha", ari="0.5"),
         dict(k="x", partition="B", sha256="beta", ari="0.5")]
    b = [dict(a[1], partition="Z"), dict(a[0], partition="Y")]
    assert all(not cs.differences(x, y) for _, x, y in cs.pair_rows(a, b, ("k",)))
    assert cs.differences(a[0], b[0]) == ["sha256"]
    b.append(b[0])
    assert len(list(cs.pair_rows(a, b, ("k",)))) == 3


def test_composition():
    truth = [1, 1, 2, 2, 2]
    a = cs.matrix_counts(truth, np.array([7, 7, 8, 8, 7]))
    b = cs.matrix_counts(truth, np.array([8, 8, 7, 7, 8]))
    assert a.equals(b) and a.equals(pd.DataFrame([[2, 0], [1, 2]], index=[1, 2]))
    assert not a.equals(cs.matrix_counts(truth, np.array([7, 8, 7, 8, 7])))


def test_primary_subset_and_failure_log(tmp_path, monkeypatch):
    ref, out = tmp_path / "ref", tmp_path / "out"
    monkeypatch.setattr(cs, "V2", ref)
    monkeypatch.setattr(cs, "OUT", out)
    for key in ("x", "y"):
        (ref / "paths" / key).mkdir(parents=True)
    (out / "logs").mkdir(parents=True)
    header = "key,method,eligibility,criterion,partition,sha256,value,wall_s\n"
    x = "x,halfline,2-101,modularity,P1,abc,0.3,42\n"
    (ref / "criterion_selection.csv").write_text(header + x + x.replace("x,", "y,"))
    filename = out / "criterion_selection.csv"
    filename.write_text(header + x.replace("P1", "A").replace("42", "3"))
    audit = cs.Audit(["x"])
    audit.table("criterion_selection", cs.CHOICE)
    assert audit.summary[0]["status"] == "PASS"
    filename.write_text(header + x.replace("abc", "def"))
    audit = cs.Audit(["x"])
    audit.table("criterion_selection", cs.CHOICE)
    assert audit.finish()[0]["status"] == "FAIL"
    log = json.loads(next((out / "logs").glob("*.jsonl")).read_text())
    assert log["reference"]["sha256"] == "abc" and log["current"]["sha256"] == "def"
