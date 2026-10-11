"""Headless access to the pinned CLASS4GL numerical core, without global-data imports."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
from pathlib import Path
import sys,ast,importlib.util
ROOT=Path(__file__).resolve().parent
CORE=Path(CLASS4GL)/'class4gl'
sys.path.insert(0,str(CORE))
spec=importlib.util.spec_from_file_location('class4gl_pinned_core',CORE/'model.py')
core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)

def upstream_example():
    # Read only literal input assignments from the upstream documented example.
    tree=ast.parse((CORE/'simulations/runmodel.py').read_text())
    x=core.model_input()
    for node in tree.body:
        if isinstance(node,ast.Assign) and len(node.targets)==1:
            t=node.targets[0]
            if isinstance(t,ast.Attribute) and isinstance(t.value,ast.Name) and t.value.id=='run1input':
                try:value=ast.literal_eval(node.value)
                except ValueError:
                    if isinstance(node.value,ast.BinOp) and isinstance(node.value.op,ast.Mult):value=ast.literal_eval(node.value.left)*ast.literal_eval(node.value.right)
                    else:raise
                setattr(x,t.attr,value)
    # Explicit defaults for extensions absent from the legacy example.
    x.sw_lit=True;x.sw_ac=None;x.sw_ap=False;x.sp=x.Ps
    return x
