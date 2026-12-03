"""Check the ten-cell fixture while displaying live progress."""
import hashlib
from example_ten import ten_cells
from mml_progress import enumerate_encoded
from progress_ui import terminal

if __name__=="__main__":
    events=[]
    def show(event):
        events.append(event.copy())
        terminal(event)
    out=enumerate_encoded(**ten_cells(),workers=2,max_clusters=None,progress=show)
    lab=out.partitions.iloc[:,1:].to_numpy(dtype="<i4")
    assert hashlib.sha256(lab.tobytes(order="F")).hexdigest()=="3927f8e9ad2f5316e7ac47eebf508671364f152d56868f779974cb2c5e661aa0"
    assert len(out.intervals)==len(out.scores)==12
    assert out.recommendation.loc[0,"recommended_resolution"]=="81/92"
    assert events[-1]["phase"]=="complete" and events[-1]["job_complete"]
    assert not any(e["job_complete"] for e in events[:-1])
    assert events[-1]["roots_total"]>0 and events[-1]["roots_closed"]==events[-1]["roots_total"]
    print("Verified 12 partitions, 12 intervals and the final progress event.")
