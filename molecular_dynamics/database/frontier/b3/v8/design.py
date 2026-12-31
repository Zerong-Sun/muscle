"""Generate standalone v4-compatible proposal functions for paired ablations."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
base = (HERE.parent / "v7/compact/generator.py").read_text()
# Each element adjusts only the 64 fields already drawn by compact.
block = """
    # Scale extra directions by the interior RMS of the original field.
    def unit(v):
        return v / np.maximum(np.sqrt(np.mean(norm(v[:, 3:-3])**2, axis=1))[:, None, None], 1e-10)
    high = modes[:, 9:17] @ rng.normal(size=(32, 8, 3))
    low = move[:32]
    # Isolate a flexible stretch. Penalize non-local packing, preserve the
    # anchoring ends with a raised cosine, and rotate around the end chord.
    width = rng.integers(4, 10, 32)
    density = ((gap >= 4) & (dist < .90)).sum(1)
    smooth = np.convolve(density, np.ones(5)/5, mode="same")
    weight = (1 + smooth)**-1.5
    weight[:6] = weight[-6:] = 0.
    center = rng.choice(n, size=32, p=weight/weight.sum())
    left, right = np.maximum(1,center-width), np.minimum(n-2,center+width)
    t = (i[None,:]-left[:,None])/(right-left)[:,None]
    envelope = np.sin(np.pi*np.clip(t,0,1))**2
    chord = a[right]-a[left]
    chord /= np.maximum(norm(chord)[:,None],1e-12)
    loop = np.cross(chord[:,None,:], a[None,:,:]-a[left,None,:]) * envelope[...,None]
    loop *= rng.choice([-1,1],size=(32,1,1))
    # Pair every motion with its opposite. No extra candidates or resampling.
    field = unit(low) + HIGH * unit(high) + LOOP * unit(loop)
    move = np.concatenate([field,-field])
"""
contact = """
    # Sparse directional distance targets from A and the unprojected proposal.
    # Reinforce up to six separating or closing weak edges. Do not restrain MD.
    ci,cj = g.core
    edge = ((g.d0>=.59)&(g.d0<=.77)) | ((g.d0>=.83)&(g.d0<=1.20))
    ci,cj,d0 = ci[edge],cj[edge],g.d0[edge]
    init = norm(x[:,ci]-x[:,cj])
    sign = np.where(d0<=.77,1.,-1.)
    score = (init-.80)*sign - .35*np.abs(d0-.80)
    kbest = np.argsort(-score,axis=1)[:,:6]
    rows,cols = np.where(np.take_along_axis(score,kbest,axis=1)>-.05)
    ix = kbest[rows,cols]
    edge_u,edge_v = ci[ix],cj[ix]
    goal = np.where(sign[ix]>0, .94, .68)
"""
project = """
        if k < 21:
            link = x[rows,edge_u]-x[rows,edge_v]
            size = np.maximum(norm(link),1e-12)
            error = sign[ix]*np.minimum(0.,sign[ix]*(size-goal))
            shift = STRENGTH*link*(error/size)[:,None]
            np.add.at(step,(rows,edge_u),-shift)
            np.add.at(step,(rows,edge_v),shift)
"""
variants = {
    "adaptive": (".24 * ratio", ".28 * ratio", 0.03),
    "anchored": (".24 * ratio", ".28 * ratio", 0.10),
    "sparse": (".16 * ratio", ".20 * ratio", 0.08),
    "sector": (".28 * ratio", ".32 * ratio", 0.08),
    "interface": (".24 * ratio", ".28 * ratio", 0.06),
    "opening": (".24 * ratio", ".28 * ratio", 0.045),
    "patch": (".24 * ratio", ".28 * ratio", 0.08),
    "extended": (".24 * ratio", ".28 * ratio", 0.05),
    "loop": (0, 0.38, 0),
    "high": (0.38, 0, 0),
    "joint": (0.22, 0.22, 0),
    "contact": (0, 0, 0.16),
    "coupled": (0.22, 0.22, 0.16),
    "light": (0.10, 0.10, 0.16),
    "mixed": (".32 * mix", ".36 * mix", 0.16),
}


def generate(name, high, loop, strength):
    data = base.replace("vals, modes =", "vals, eigen =").replace("modes[:, 1:9]", "eigen[:, 1:9]")
    extra = (
        block.replace("modes[:, 9:17]", "eigen[:, 9:17]")
        .replace("HIGH", str(high))
        .replace("LOOP", str(loop))
    )
    if "ratio" in str(high):
        extra = extra.replace(
            "    field =", "    ratio = min(1., vals[1]/max(vals[3],1e-9))\n    field ="
        )
    if name in ("sparse", "sector"):
        data = data.replace("* 0.075", "* 0.040")
    if name == "sector":
        data = data.replace("0.187, 0.224", "0.180, 0.213")
    if name == "mixed":
        extra = extra.replace(
            "    field =", "    mix = (np.arange(32)[:,None,None] >= 16)\n    field ="
        )
    if high or loop:
        data = data.replace("    move = align(a +", extra + "    move = align(a +")
    if strength:
        data = data.replace("    # Restore local", contact + "    # Restore local")
        data = data.replace(
            "        x += step", project.replace("STRENGTH", str(strength)) + "        x += step"
        )
    if name in ("interface", "opening", "patch", "extended"):
        data = data.replace("    ci,cj,d0 =", "    edge &= (cj-ci>=8)\n    ci,cj,d0 =")
        data = data.replace("-.05)", "-.10)").replace(".94, .68", "1.02, .64")
        if name == "opening":
            data = data.replace("edge &= (cj-ci>=8)", "edge &= (cj-ci>=8) & (g.d0<=.77)")
        if name == "extended":
            data = data.replace("0.187, 0.224", "0.207, 0.247")
        if name != "interface":
            data = data.replace(
                "        x += step",
                """            # Move the flanking beads gently in the same direction.
            for offset, taper in ((1,.65),(-1,.65),(2,.30),(-2,.30)):
                np.add.at(step,(rows,edge_u+offset),-shift*taper)
                np.add.at(step,(rows,edge_v+offset),shift*taper)
        x += step""",
            )
    path = HERE / name
    path.mkdir(exist_ok=True)
    (path / "generator.py").write_text(data)


if __name__ == "__main__":
    for name, pars in variants.items():
        generate(name, *pars)
