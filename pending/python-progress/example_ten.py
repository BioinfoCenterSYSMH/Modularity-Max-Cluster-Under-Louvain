"""Small, standalone example from the MML ten-cell fixture; run python example_ten.py."""
import hashlib

from mml_native import enumerate_encoded


def ten_cells():
    return dict(n=10, k=3, cell_names=[f"cell{x}" for x in range(1,11)],
                i=[1,1,2,1,2,3,3,4,4,5,5,6,6,7,7,8,7,8,9],
                j=[2,3,3,4,4,4,5,5,6,6,7,7,8,8,9,9,10,10,10],
                types=[1,2,2,3,3,2,3,2,3,2,3,2,3,2,3,2,3,2,1],
                values=[1.0, 0.5, 0.2], overlap=[3,2,1])


if __name__ == "__main__":
    result = enumerate_encoded(**ten_cells(), workers=2)
    m = result.partitions.iloc[:,1:].to_numpy(dtype="<i4")
    assert hashlib.sha256(m.tobytes(order="F")).hexdigest() == (
        "3927f8e9ad2f5316e7ac47eebf508671364f152d56868f779974cb2c5e661aa0")
    assert len(result.scores) == len(result.intervals) == 12
    assert result.recommendation.loc[0,"recommended_resolution"] == "81/92"
    print(result.intervals.to_string(index=False))
    print(result.recommendation.to_string(index=False))
