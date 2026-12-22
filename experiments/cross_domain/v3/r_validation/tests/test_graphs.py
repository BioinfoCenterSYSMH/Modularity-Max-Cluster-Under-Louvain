"""Synthetic CSC fixtures for the R graph handoff, independent of Seurat."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import graphs


@pytest.fixture
def triangle_graph(tmp_path):
    inputs = tmp_path / "inputs"
    returned = tmp_path / "returned"
    returned.mkdir()
    spec = graphs.prepare("smoke", inputs)
    assert json.loads(json.dumps(spec)) == spec
    assert (spec["n"], spec["k"], spec["components"], spec["edges"]) == (105, 2, 35, 105)
    triples = np.fromfile(inputs / "edges.bin", dtype="<i4").reshape(-1, 3)
    expected = [(a+i, a+j, 1) for a in range(0, 105, 3) for i, j in ((0, 1), (0, 2), (1, 2))]
    np.testing.assert_array_equal(triples, expected)
    block = (np.ones((3, 3)) - np.eye(3)) / 3
    graph = sparse.block_diag([block] * 35, format="csc")
    graph.eliminate_zeros()
    graph.indices.astype("<i4").tofile(returned / "i.bin")
    graph.indptr.astype("<i4").tofile(returned / "p.bin")
    graph.data.astype("<f8").tofile(returned / "x.bin")
    (returned / "ids.txt").write_text("".join(f"{i}\n" for i in range(105)), encoding="ascii")
    return inputs, returned


def test_graph_identity(triangle_graph):
    result = graphs.verify(*triangle_graph)
    assert json.loads(json.dumps(result)) == result
    assert result["status"] == "PASS" and result["r_exact_weights"]
    assert result["r_components"] == 35 and result["r_edges"] == 105


@pytest.mark.parametrize("file", ["i.bin", "p.bin", "x.bin", "ids.txt"])
def test_single_bit_change(triangle_graph, file):
    # On x this perturbation preserves the inferred integer t but changes the weight by one ULP.
    inputs, returned = triangle_graph
    path = returned / file
    raw = bytearray(path.read_bytes())
    raw[0] ^= 1
    path.write_bytes(raw)
    with pytest.raises(ValueError):
        graphs.verify(inputs, returned)


def test_immutable_inputs(triangle_graph):
    inputs, returned = triangle_graph
    (inputs / "edges.bin").write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="inputs changed"):
        graphs.verify(inputs, returned)
    with pytest.raises(ValueError, match="Existing input differs"):
        graphs.prepare("smoke", inputs)
    assert (inputs / "edges.bin").read_bytes() == b"corrupt"
