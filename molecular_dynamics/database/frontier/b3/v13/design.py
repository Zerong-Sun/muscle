"""Generate A-only variants. No supplementary trials, integration or selection."""

from pathlib import Path

root = Path(__file__).resolve().parent
base = (root.parent / "v11/clasp/generator.py").read_text()
# low and high RMS targets (nm), smoothing and closing bias
variants = {
    "scale": (0.158, 0.189, 0.0, 0.0),
    "flank": (0.158, 0.189, 0.30, 0.0),
    "hinge": (0.158, 0.189, 0.30, 0.16),
}


def make(key, params):
    low, high, mix, close = params
    # Same local rotations, signs, centres, spans and amplitude draws as clasp.
    src = (
        base[: base.index("    move*=np.minimum")]
        + f"""    radius={low}+({high}-{low})*(amp-.148)/(.185-.148)
    smooth=move.copy()
    smooth[:,1:-1]=.5*move[:,1:-1]+.25*(move[:,:-2]+move[:,2:])
    move=(1-{mix})*move+{mix}*smooth
    size=np.sqrt((norm(move[:,3:-3])**2).mean(1))
    move*=np.minimum(radius/np.maximum(size,.001),2.5)[:,None,None]
"""
        + base[base.index("    x=a+move") :]
    )
    src = src.replace("score+=0.11*cross", "score+=(0.11+" + str(close) + ")*cross")
    # Correct norm loss within the existing projection sweeps. Leave the last
    # sweeps to the chain geometry. Clip correction near degenerate rotations.
    src = src.replace(
        "        x += step",
        """        x += step
        if k in (5,13,21,25):
            dx=align(x,a)-a
            length=np.sqrt((norm(dx[:,3:-3])**2).mean(1))
            factor=np.clip(radius/np.maximum(length,.001),.93,1.12)
            x=a+dx*factor[:,None,None]""",
    )
    folder = root / key
    folder.mkdir(exist_ok=True)
    (folder / "generator.py").write_text(src)


if __name__ == "__main__":
    for k, v in variants.items():
        make(k, v)
