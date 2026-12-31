"""Generate stand-alone A-only variants, one local perturbation per draw."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
base = (HERE.parent / "v8/opening/generator.py").read_text()
tail = base[base.index("    # Restore local") :]
body = """def proposals(g, rng):
    import numpy as np
    from model import align, norm
    a=g.a
    n=len(a)
    i=np.arange(n)
    gap=abs(i[:,None]-i)
    dist=norm(a[:,None]-a)
    density=((dist<.90)&(gap>=4)).sum(1)
    smooth=np.convolve(density,np.ones(5)/5,'same')
    weight=(1+smooth)**-POWER
    weight[:4]=weight[-4:]=0
    # Stratify 64 draws on sparse stretches. No extra candidates.
    center=np.searchsorted(np.cumsum(weight/weight.sum()),(np.arange(64)+rng.random(64))/64)
    rng.shuffle(center)
    width=rng.integers(LOW,HIGH,64)
    left=np.maximum(center-width,0)
    right=np.minimum(center+width,n-1)
    u=np.clip((i[None]-left[:,None])/(right-left)[:,None],0,1)
    shape=np.sin(np.pi*u)**1.5
    def unit(x):
        return x/np.maximum(norm(x)[...,None],1e-10)
    axis=unit(a[right]-a[left])
    radial=a[None]-a[left,None]
    tangent=np.cross(axis[:,None],radial)
    lever=np.cross(tangent,axis[:,None])
    angle=rng.uniform(.40,2.45,64)*rng.choice([-1,1],64)
    theta=angle[:,None,None]*shape[...,None]**.4
    turn=tangent*np.sin(theta)+lever*(np.cos(theta)-1)
    # Draw a direction toward the interior or a nearby packing partner.
    partner=(gap[center]>=8)&(dist[center]>.84)&(dist[center]<1.6)
    scores=partner*rng.random(partner.shape)
    inward=unit(a.mean(0)-a[center])
    toward=unit(a[scores.argmax(1)]-a[center])
    toward[~partner.any(1)]=inward[~partner.any(1)]
    noise=unit(rng.normal(size=(64,3)))
    direction=unit(DIRECTION)
    move=TURN*turn+SHIFT*shape[...,None]*direction[:,None]
    move=align(a+move,a)-a
    size=np.sqrt((norm(move[:,3:-3])**2).mean(1))
    amp=rng.uniform(AMIN,AMAX,64)
    move*=np.minimum(amp/np.maximum(size,.001),2.5)[:,None,None]
    x=a+move
    # Restrict reinforcement to nearby changed contacts of this same segment.
    ci,cj=g.core
    mask=(cj-ci>=6)&(((g.d0>=.55)&g.native)|((g.d0>=.83)&(g.d0<=1.28)))
    ci,cj,d0=ci[mask],cj[mask],g.d0[mask]
    init=norm(x[:,ci]-x[:,cj])
    sign=np.where(d0<=.77,1.,-1.)
    involvement=np.maximum(shape[:,ci],shape[:,cj])
    score=(init-.80)*sign-.45*abs(d0-.80)+.08*involvement
    score[involvement<.1]=-100
    best=np.argsort(-score,axis=1)[:,:6]
    rows,cols=np.where(np.take_along_axis(score,best,axis=1)>.03)
    ix=best[rows,cols]
    edge_u,edge_v=ci[ix],cj[ix]
    goal=np.where(sign[ix]>0,1.03,.62)
"""
variants = {
    "arc": (3, 5, 12, "noise", 1, 0, 0.14, 0.19, 0.055),
    "capture": (3, 6, 13, "toward+.5*noise", 0.22, 0.68, 0.13, 0.18, 0.065),
    "inside": (3, 6, 14, "inward+.65*noise", 0.25, 0.72, 0.125, 0.175, 0.055),
    "free": (3, 6, 14, "noise", 0.2, 0.75, 0.13, 0.18, 0.055),
    "light": (3, 6, 14, "toward+.45*noise", 0.12, 0.72, 0.11, 0.16, 0.03),
    "hinge": (4, 7, 16, "noise", 1, 0, 0.115, 0.17, 0.035),
    "surface": (4, 7, 16, "inward+.5*noise", 0.15, 0.75, 0.12, 0.17, 0.04),
    "reach": (4, 6, 14, "toward+.5*noise", 0.22, 0.68, 0.16, 0.21, 0.08),
}


def generate(name, values):
    src = body
    for k, v in zip("POWER LOW HIGH DIRECTION TURN SHIFT AMIN AMAX".split(), values):
        src = src.replace(k, str(v))
    src += tail.replace("0.045*link", str(values[-1]) + "*link")
    folder = HERE / name
    folder.mkdir(exist_ok=True)
    (folder / "generator.py").write_text(src)


if __name__ == "__main__":
    for k, v in variants.items():
        generate(k, v)


# Rotate short loops around an offset chord. Preserve local bonds by using
# almost constant angle inside, taper at the anchors. Test mild core contraction.
def sweep(name, power, low, high, compression, taper, strength, offset, inner):
    generate(name, (power, low, high, "noise", 1, 0, 0.132, 0.181, strength))
    dst = HERE / name / "generator.py"
    s = dst.read_text().replace("shape[...,None]**.4", f"shape[...,None]**{taper}")
    s = s.replace(
        "    left=np.maximum(center-width,0)",
        f"""    offset=rng.integers(-{offset},{offset + 1},64)
    center=np.clip(center+offset,3,n-4)
    left=np.maximum(center-width,0)""",
    )
    s = s.replace(
        "    x=a+move",
        f"""    # A weak distributed contraction can accompany the local motion.
    x=a+move+{compression}*(a.mean(0)-a)
    x+={inner}*shape[...,None]*inward[:,None]""",
    )
    dst.write_text(s)


sweeps = {
    "pivot": (5, 4, 10, 0, 0.05, 0.05, 1, 0),
    "swing": (5, 4, 10, 0.023, 0.4, 0.055, 1, 0),
    "contract": (4, 5, 12, 0.04, 0.4, 0.055, 0, 0.05),
    "taper": (5, 5, 10, 0, 0.65, 0.055, 0, 0),
    "short": (5, 4, 8, 0.02, 0.4, 0.05, 0, 0),
    "long": (4, 6, 13, 0.02, 0.25, 0.04, 2, 0.08),
    "dense": (7, 5, 12, 0.02, 0.4, 0.055, 0, 0),
    "cross": (6, 5, 11, 0.035, 0.4, 0.025, 0, 0.12),
}
if __name__ == "__main__":
    for k, v in sweeps.items():
        sweep(k, *v)
