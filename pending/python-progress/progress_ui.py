"""Per-call progress reporting for MML. The main Python thread owns the reporter."""
from contextvars import ContextVar
from time import monotonic
import sys
import warnings

_active=ContextVar("mml_progress_reporter",default=None)
_phases=("validating","building_graph","planning","enumerating","merging","scoring")

class Reporter:
    def __init__(self,sink):
        self.sink=sink;self.start=monotonic()
        self.native_done=0;self.total=None;self.leaves=0;self.previous=None;self.last_time=-10.
    def send(self,phase):
        elapsed=monotonic()-self.start
        sig=(phase,self.native_done,self.total)
        if self.previous==sig and elapsed-self.last_time<1.:return
        self.previous=sig;self.last_time=elapsed
        if self.sink is False:return
        e=dict(phase=phase,roots_closed=self.native_done,roots_total=self.total,local_decision_leaves=self.leaves,
               elapsed_s=round(elapsed,4),job_complete=(phase=="complete"))
        try:
            if self.sink is True: terminal(e)
            else:self.sink(e)
        except Exception as err:
            self.sink=False
            try:warnings.warn(f"Progress display disabled: {err}",RuntimeWarning)
            except Exception:pass
    def native(self,lib,ct,token):
        if self.sink is False:return
        buf=(ct.c_uint64*4)()
        lib.mml_sample(token,buf)
        phase,done,total,self.leaves=buf
        self.native_done=done
        if phase>=3:self.total=total
        self.send(_phases[phase])

def terminal(e):
    phase=e["phase"];fra=""
    if e["roots_total"]:
        x,y=e["roots_closed"],e["roots_total"]
        w=16*x//y
        fra=f"roots [{'#'*w}{'-'*(16-w)}] {x}/{y} | "
    elif e["roots_total"]==0:fra="no eligible roots | "
    msg=f"MML {phase:14s} | {fra}local branch leaves {e['local_decision_leaves']} | {e['elapsed_s']:.1f} s"
    tty=getattr(sys.stderr,"isatty",lambda:False)()
    print(("\r" if tty else "")+msg.ljust(98),file=sys.stderr,
          end=("" if tty and phase not in ("complete","failed","interrupted") else "\n"),flush=True)

def run(fn,args,kwargs,progress):
    if progress is None or progress is False:return fn(*args,**kwargs)
    if progress is not True and not callable(progress):raise TypeError('progress must be True, False, or a callback')
    p=Reporter(progress);ctx=_active.set(p)
    try:
        p.send("validating")
        res=fn(*args,**kwargs)
    except BaseException as exc:
        p.send("interrupted" if isinstance(exc,KeyboardInterrupt) else "failed")
        raise
    else:
        p.send("complete")
        return res
    finally:_active.reset(ctx)
