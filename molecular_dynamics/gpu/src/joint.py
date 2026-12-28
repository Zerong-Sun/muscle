"""Branch-free OpenCL factors for the fixed V2 Villin benchmark."""
from pathlib import Path
import json

MODES=('joint7','even7','joint8','grad12')


def literal(v):
    return float(v).hex()+'f'


def chain(co, x):
    p=literal(co[-1])
    for c in co[-2::-1]:
        p=f'fma({p},{x},{literal(c)})'
    return p


def formula(mode):
    fits=json.loads(Path(__file__).with_name('joint.json').read_text())
    f=fits['joint7' if mode=='even7' else mode]
    a,b=f['logs']
    # No division, table lookup or distance-dependent formula selection.
    def eval_poly(co):
        if mode=='joint7':
            return chain(co,'r')
        return f'fma({chain(co[1::2],"r2")},r,{chain(co[::2],"r2")})'
    return f"""    const float envelope = native_exp2(fma({literal(-a)},r,{literal(-b)}*r2));
    const float factor = envelope*{eval_poly(f['p'])};
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    erfcAlphaR = envelope*{eval_poly(f['q'])};
#endif
"""
