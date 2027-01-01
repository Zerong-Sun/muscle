"""Shape each of the original 64 motions using its localization on A, without extra trials."""

from pathlib import Path

root = Path(__file__).resolve().parent
base = (root.parent / "v11/clasp/generator.py").read_text()
# Local peak displacement after fitting internal coordinates. A concentrated motion
# should not be drowned out by motion spread along an entire chain.
variants = {
    "focus": (0.48, 0.78, 1.00, 0.0, 0.05, 0.0),
    "ridge": (0.56, 0.76, 0.98, 0.05, 0.055, 0.08),
    "curl": (0.58, 0.72, 0.96, 0.02, 0.04, 0.18),
    "blend": (0.70, 0.67, 0.96, 0.0, 0.05, 0.32),
}


def generate(key, params):
    low, mn, mx, boost, force, mix = params
    motion = f"""    # Smooth across adjacent residues while preserving the displacement norm.
    mid=move.copy()
    mid[:,1:-1]=.5*move[:,1:-1]+.25*(move[:,:-2]+move[:,2:])
    move=(1-{mix})*move+{mix}*mid
    step_size=norm(move[:,3:-3])
    fraction=step_size.max(1)
    rel=np.clip((fraction-{mn})/({mx}-{mn}),0,1)
    gain={low}+(1+({boost})-{low})*rel
    gain=gain[:,None,None]
    x=a+gain*(move+0.022*(a.mean(0)-a)+0.1*shape[...,None]*inward[:,None])
"""
    src = base[: base.index("    x=a+move")] + motion + base[base.index("    # Restrict") :]
    src = src.replace("0.05*link", str(force) + "*link")
    path = root / key
    path.mkdir(exist_ok=True)
    (path / "generator.py").write_text(src)


if __name__ == "__main__":
    for k, v in variants.items():
        generate(k, v)
