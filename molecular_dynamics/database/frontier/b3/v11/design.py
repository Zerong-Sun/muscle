"""Draw 64 local turns in families. Keep selection, integration and follow-up blind."""

from pathlib import Path

root = Path(__file__).resolve().parent
base = (root.parent / "v10/cross/generator.py").read_text()
# Each stratum shares its local center, width and rotation sense. Small angular jitter
# retains within-stratum variation. No additional proposals or preselection.
variants = {
    "bundle": (16, 5, 11, 6, 0.14, 0.182, 0.12, 0.035, 0.04, 0.4, 0.09),
    "latch": (8, 4, 10, 4, 0.166, 0.207, 0.07, 0.022, 0.06, 0.2, 0.18),
    "brace": (16, 6, 14, 3, 0.157, 0.20, 0.06, 0.02, 0.05, 0.1, 0.2),
    "clasp": (32, 4, 9, 5, 0.148, 0.185, 0.10, 0.022, 0.05, 0.07, 0.11),
}


def design(name, values):
    groups, lo, hi, power, amin, amax, drift, shrink, strength, taper, bonus = values
    src = base[: base.index("    # Stratify")].replace("**-6", f"**-{power}")
    src += f"""    groups={groups}
    centers=np.searchsorted(np.cumsum(weight/weight.sum()),(np.arange(groups)+rng.random(groups))/groups)
    family=np.repeat(np.arange(groups),64//groups)
    center=centers[family]
    width=rng.integers({lo},{hi},groups)[family]
"""
    src += base[base.index("    left=") : base.index("    angle=")]
    src += """    angle=(rng.uniform(.50,2.32,groups)*rng.choice([-1,1],groups))[family]+rng.normal(0,.17,64)
"""
    src += base[base.index("    theta=") : base.index("    # Draw")].replace("**0.4", f"**{taper}")
    src += f"""    inward=unit(a.mean(0)-a[center])
    move=align(a+turn,a)-a
    size=np.sqrt((norm(move[:,3:-3])**2).mean(1))
    amp=rng.uniform({amin},{amax},64)
    move*=np.minimum(amp/np.maximum(size,.001),2.5)[:,None,None]
    x=a+move+{shrink}*(a.mean(0)-a)+{drift}*shape[...,None]*inward[:,None]
"""
    src += base[base.index("    # Restrict") : base.index("    score[involvement")]
    src += f"""    # Prefer reachable closing pairs on opposite sides of the moving boundary.
    cross=np.abs(shape[:,ci]-shape[:,cj])
    score+={bonus}*cross*(sign<0)
    score[(sign<0)&(init>.94)]=-100
"""
    src += base[base.index("    score[involvement") :].replace("0.025*link", f"{strength}*link")
    path = root / name
    path.mkdir()
    (path / "generator.py").write_text(src)


if __name__ == "__main__":
    for k, v in variants.items():
        design(k, v)
