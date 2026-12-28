"""Specialize one GPU-scored coefficient vector at build time; no runtime table."""
import json
from pathlib import Path

from joint import chain, literal


def formula(c=None):
    if c is None:
        c=json.loads(Path(__file__).with_name('fp7.json').read_text())
    assert len(c)==24 and c[3] in (0,1)
    a,b,k,order=map(float,c[:4])
    x,y=((-a,'r'),(-b,'r2'))
    if order:
        x,y=y,x
    exponent=f'fma({literal(x[0])},{x[1]},fma({literal(y[0])},{y[1]},{literal(k)}))'

    def polynomial(co):
        return f'fma({chain(co[1::2],"r2")},r,{chain(co[::2],"r2")})'
    return f"""    const float envelope = native_exp2({exponent});
    const float factor = envelope*{polynomial(c[4:12])};
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    erfcAlphaR = envelope*{polynomial(c[12:23])};
#endif
"""
