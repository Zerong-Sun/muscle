"""Factorial probes on released data only. Emit stand-alone A-only generators."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
base = (HERE.parent / "v8/opening/generator.py").read_text()
# Center count, proposal amplitude range, angular scatter, opening gain,
# extra modes, radial strata for either sign, minimum opening distance.
variants = {
    "spread": (16, 0.187, 0.224, 0.075, "1.", 1, False, 1.02),
    "radial": (4, 0.164, 0.214, 0.075, "1.", 1, False, 1.02),
    "quiet": (4, 0.187, 0.224, 0.025, "1.", 1, False, 1.02),
    "soft": (4, 0.187, 0.224, 0.075, "gain", 1, False, 1.02),
    "focus": (4, 0.187, 0.224, 0.025, "gain", 1, False, 1.02),
    "shell": (4, 0.160, 0.222, 0.045, "gain", 1, True, 1.02),
    "broad": (16, 0.160, 0.222, 0.045, "gain", 1, True, 1.02),
    "strong": (4, 0.187, 0.224, 0.025, "gain", 1, False, 1.09),
    "smooth": (4, 0.187, 0.224, 0.025, "gain", 0, False, 1.02),
    "tight": (4, 0.180, 0.212, 0.025, "gain", 1, False, 1.02),
}


def emit(name, groups, lo, hi, noise, scale, high, strata, goal):
    src = (
        base.replace("Four independent", f"{groups} independent")
        .replace("% 4", "% " + str(groups))
        .replace("size=(4, 2, 3)", f"size=({groups}, 2, 3)")
        .replace("* 0.075", "* " + str(noise))
        .replace("0.187, 0.224", f"{lo}, {hi}")
        .replace("1.02, .64", f"{goal}, .64")
    )
    if strata:
        src = src.replace(
            "    # Scale extra",
            f"""    # Interleave inner and outer shells for both signs of each direction.
    outer = (np.arange(64) % 32 // {groups}) % 2
    amplitude = (amplitude + {lo} + outer[:,None,None] * {hi - lo}) / 2

    # Scale extra""",
        )
    if scale == "gain":
        src = src.replace(
            "    field =",
            """    # Avoid forcing already mobile hinges apart; keep full gain for dense graphs.
    gain = min(1., ratio/.30)
    field =""",
        ).replace("0.045*link", "0.045*gain*link")
    if not high:
        src = src.replace(" + .24 * ratio * unit(high) + .28 * ratio * unit(loop)", "")
    path = HERE / name
    path.mkdir(exist_ok=True)
    (path / "generator.py").write_text(src)


if __name__ == "__main__":
    for k, p in variants.items():
        emit(k, *p)


def pair_modes(name, basis, independent, high, spread, amplitude, strength):
    # Distribute shared axes across both signs of the second mode.
    emit(name, 4, *amplitude, spread, "gain", high, False, 1.02)
    dest = HERE / name / "generator.py"
    src = dest.read_text()
    block = """    # Sample correlated displacements along the two slowest graph modes.
    direction = rng.normal(size=(16,3))
    if BASIS == "axes":
        frame = np.linalg.svd(a-a.mean(0),full_matrices=False)[-1]
        direction = frame[np.arange(16)%3] + 0.34*direction
    if BASIS == "transverse":
        v = eigen[:,1] @ a
        v /= max(norm(v),1e-12)
        direction -= (direction@v)[:,None]*v
    direction /= np.maximum(norm(direction)[:,None],1e-12)
    shared = np.tile(direction,(2,1))
    z[:,0] += shared
    z[:,1] += shared * np.repeat([1.,-1.],16)[:,None]
    if INDEPENDENT:
        z[::2,:2] += axis[groups[::2]] - np.stack([shared[::2], shared[::2]*np.repeat([1.,-1.],16)[::2,None]],axis=1)
"""
    src = src.replace(
        "    z[:, :2] += axis[groups]\n",
        block.replace("BASIS", repr(basis)).replace("INDEPENDENT", str(independent)),
    )
    src = src.replace("0.045*gain*link", f"{strength}*gain*link")
    dest.write_text(src)


paired = {
    "parallel": ("random", False, 1, 0.075, (0.187, 0.224), 0.045),
    "principal": ("axes", False, 1, 0.075, (0.187, 0.224), 0.045),
    "bend": ("transverse", False, 1, 0.075, (0.187, 0.224), 0.045),
    "axial": ("axes", False, 0, 0.04, (0.180, 0.235), 0.045),
    "side": ("transverse", False, 0, 0.04, (0.180, 0.235), 0.045),
    "blend": ("transverse", True, 1, 0.075, (0.187, 0.224), 0.045),
    "split": ("axes", True, 1, 0.075, (0.187, 0.224), 0.045),
    "concert": ("random", True, 1, 0.075, (0.187, 0.224), 0.045),
}
if __name__ == "__main__":
    for k, v in paired.items():
        pair_modes(k, *v)


# Compare clustered transverse bends with independent opening on compact graphs.
def clustered(name, n, noise, amplitude, adaptive=True, full=False):
    emit(name, 4, *amplitude, noise, "gain", 1, False, 1.02)
    dest = HERE / name / "generator.py"
    src = dest.read_text()
    start = src.index("    z = rng.normal")
    stop = src.index("    move = np.einsum")
    src = (
        src[:start]
        + f"""    # Prefer coordinated bends across a distinct slow hinge.
    ratio = min(1., vals[1]/max(vals[3],1e-9))
    bend = ratio < .25 or {not adaptive}
    z = rng.normal(size=(32, modes.shape[1], 3)) * ({noise} if bend else .075)
    if bend:
        direction = rng.normal(size=({n},3))
        v = eigen[:,1] @ a
        v /= max(norm(v),1e-12)
        direction -= (direction@v)[:,None]*v
        direction /= np.maximum(norm(direction)[:,None],1e-12)
        shared = direction[np.arange(32)%{n}]
        z[:,0] += shared
        z[:,1] += shared * np.repeat([1.,-1.],16)[:,None]
    else:
        z[:,:2] += axis[groups]
"""
        + src[stop:]
    )
    src = src.replace(
        f"rng.uniform({amplitude[0]}, {amplitude[1]}, (64, 1, 1))",
        f"rng.uniform({amplitude[0]} if bend else .187, {amplitude[1]} if bend else .224, (64, 1, 1))",
    )
    if full:
        src = src.replace("gain = min(1., ratio/.30)", "gain = 1.")
    dest.write_text(src)


clusters = {
    "duo": (2, 0.075, (0.187, 0.224)),
    "quartet": (4, 0.075, (0.187, 0.224)),
    "octet": (8, 0.075, (0.187, 0.224)),
    "gated": (16, 0.075, (0.187, 0.224)),
    "slim": (4, 0.04, (0.187, 0.224)),
    "wide": (4, 0.075, (0.198, 0.24)),
    "diffuse": (4, 0.075, (0.187, 0.224), False),
    "undamped": (4, 0.075, (0.187, 0.224), True, True),
}
if __name__ == "__main__":
    for k, v in clusters.items():
        clustered(k, *v)
