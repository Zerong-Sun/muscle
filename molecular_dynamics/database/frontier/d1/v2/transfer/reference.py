"""Run common preparation and local short-time controls on OpenCL."""

from time import perf_counter as now

start = now()
from pathlib import Path
import sys, json, time
from ...v1.panel import sha
import numpy as np
from ....internal.system_md import create


def run(data, out, name, op, seed):
    folder = out / name
    folder.mkdir(exist_ok=True, parents=True)
    cpu = time.process_time()
    start0 = now()
    if (folder / (op + ".npz")).exists() or (folder / (op + ".json")).exists():
        raise FileExistsError(op)
    temp = 320 if op == "prep" else int(op[:3])
    warm = None if op == "prep" else np.load(folder / "prep.npz")["x0"]
    top, ctx, it, props = create(data, name, seed, warm)
    ca = np.array([a.index for a in top.atoms() if a.name == "CA"])
    init = now() - start
    it.setTemperature(float(temp))
    ctx.setVelocitiesToTemperature(float(temp), seed)
    ctx.applyVelocityConstraints(1.0e-6)
    t = now()
    if op == "prep":
        it.setFriction(10.0)
        it.step(200)
        st = ctx.getState(positions=True, energy=True)
        x0 = st.getPositions(asNumpy=True)._value
        assert np.isfinite(x0).all()
        np.savez_compressed(folder / "prep.npz", x0=x0, ca=ca)
        e = [st.getPotentialEnergy()._value]
        steps = 200
    else:
        xyz, e = [], []
        steps = 5000
        for i in range(50):
            it.step(steps // 50)
            st = ctx.getState(energy=True, positions=True)
            e.append(st.getPotentialEnergy()._value)
            xyz.append(st.getPositions(asNumpy=True)._value[ca])
        assert np.isfinite(xyz).all()
        np.savez_compressed(folder / (op + ".npz"), xyz=xyz, ca=ca)
    assert np.isfinite(e).all()
    result = dict(
        name=name,
        op=op,
        seed=seed,
        steps=steps,
        n=top.getNumAtoms(),
        nca=len(ca),
        props=props,
        init_s=init,
        temperature_K=temp,
        wall_s=now() - start0,
        cpu_s=time.process_time() - cpu,
        pH=None,
        ligand=None,
        assembly=None,
        force_field="ff14SB",
        solvent="OBC2",
        dt_ps=0.002,
        openmm="8.6.1",
        valid_structure=True,
        valid_population=False,
        valid_force=False,
        valid_time=op != "prep",
        role="input" if op == "prep" else "evaluation_only",
        saved_ps=None if op == "prep" else 0.2,
        sha256=sha(folder / (op + ".npz")),
        code=sha(Path(__file__)),
        integrate_output_s=now() - t,
        potential=e,
    )
    (folder / (op + ".json")).write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    for op in sys.argv[3:]:
        seed = 31900 if op == "prep" else 31900 + int(op[-1])
        out = Path(sys.argv[1])
        run(out / "data", out, sys.argv[2], op, seed)
        print(sys.argv[2], op, now() - start, flush=True)
