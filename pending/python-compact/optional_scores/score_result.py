"""Exact classical modularity for the four-table result of mml_native.enumerate_encoded."""
import numpy as np
from exact_scores import ExactQ, _integer_array

def prepare_encoded(encoded):
    """Make a reusable scorer from the strictly encoded Jaccard input. Cell numbers in this interface start at one."""
    n,k=encoded['n'],encoded['k']
    o=np.asarray(encoded['overlap'])
    if o.ndim!=1 or o.dtype.kind not in 'fiu' or not np.isfinite(o).all() or np.any(o<1) or np.any(o>k) or np.any(o!=np.floor(o)):
        raise ValueError('strict Jaccard input with a positive integer k and integer overlap codes is required')
    o=o.astype(np.int32)
    if not np.array_equal(np.asarray(encoded['values']),o/(2*k-o)):
        raise ValueError('edge weights disagree with the overlap table')
    return ExactQ(n,_integer_array(encoded['i'],1,n,'i')-1,_integer_array(encoded['j'],1,n,'j')-1,
                  _integer_array(encoded['types'],1,len(o),'types')-1,k,o)

def score_result(scorer,result,cell_names):
    """Re-evaluate ordered result columns after checking the cell axis. Returns fraction strings and work counts."""
    table=result.partitions
    if table['cell'].tolist()!=list(cell_names): raise ValueError('cell order or identifiers differ')
    ids=result.scores['partition'].tolist()
    columns=(_integer_array(table[key].to_numpy(),1,scorer.n,'membership')-1 for key in ids)
    return scorer.evaluate(columns)
