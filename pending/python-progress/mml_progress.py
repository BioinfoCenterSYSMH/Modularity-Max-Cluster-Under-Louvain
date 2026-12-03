"""Drop-in wrappers for 9044 Simple. progress=True shows the terminal; a callable receives dictionaries."""
import mml_native
from progress_ui import run

def enumerate_encoded(*args,progress=False,**kwargs):
    return run(mml_native.enumerate_encoded,args,kwargs,progress)

def enumerate_louvain(*args,progress=False,**kwargs):
    return run(mml_native.enumerate_louvain,args,kwargs,progress)
