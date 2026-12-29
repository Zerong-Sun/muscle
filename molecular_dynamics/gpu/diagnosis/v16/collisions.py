"""Offline ceiling on PME deposits removable by local aggregation.

V15 held coordinates are in topology order. "fresh" re-sorts each frame by
the current grid anchor. "lag1000" keeps the preceding frame's atom order
but deposits at current positions. The frames are 1000 steps apart, so this
is a stress case, not a replay of V14's 32-force-evaluation sort interval.
Use "topology" only as an input-order control. The OpenCL tie order, FMA,
device reciprocals and actual GPU timings are not modelled.
"""
import argparse
import csv
from pathlib import Path
import numpy as np

DIAG = Path(__file__).resolve().parents[1]
DATA = DIAG.parents[1] / 'data/v1'
GRID = np.array([42, 40, 36], np.int32)
TILES = ((6, 5, 6), (7, 8, 6), (7, 8, 9))
OFFSETS = np.arange(5, dtype=np.int32)
# OpenMM 8.6.1, openmm/reference/SimTKOpenMMRealType.h, sqrt(ONE_4PI_EPS0)
SCALE = np.float32(np.sqrt(138.93545764438198))


def read_inputs():
    box = np.array((DATA/'warm.gro').read_text().splitlines()[-1].split(), float)
    top = (DATA/'topol.top').read_text()
    assert box.shape == (3,) and 'amber99sb.ff/tip3p.itp' in top
    molecules = [l.split(';')[0].split() for l in top.split('[ molecules ]')[1].splitlines()]
    assert [m for m in molecules if m] == [['Protein', '1'], ['Other2', '1'], ['SOL', '2761']]
    charge = []
    for name in ('Protein', 'Other2'):
        data = (DATA / f'topol_{name}.itp').read_text().split('[ atoms ]')[1].split('[')[0]
        for line in data.splitlines():
            fields = line.split(';')[0].split()
            if fields and fields[0].isdigit():
                charge.append(float(fields[6]))
    # GROMACS 2025.1 amber99sb.ff/tip3p.itp [atoms], in OW HW1 HW2 order.
    charge.extend([-.834, .417, .417]*2761)
    q = np.array(charge, np.float32)*SCALE
    assert len(q) == 8867 and np.all(q != 0)
    assert abs(np.sum(abs(q), dtype=float)-55926.1) < .05  # V14 tickfive log
    return box, q


def stencil(x, box, charge):
    """Approximate the V14 order-5 recurrence and its tiny-term predicate."""
    r = x.astype(np.float32)
    inv = (1/box).astype(np.float32)
    r -= np.floor(r*inv)*box.astype(np.float32)
    s = r*inv
    u = (s-np.floor(s))*GRID.astype(np.float32)
    anchor = np.floor(u).astype(np.int32) % GRID
    d = u-np.floor(u)
    w = [1-d, d]
    for p in range(3, 6):
        div = np.float32(1/(p-1))
        w.append(div*d*w[-1])
        for j in range(p-2, 0, -1):
            w[j] = div*((d+(p-1-j))*w[j-1] + ((j+1)-d)*w[j])
        w[0] = div*(1-d)*w[0]
    weights = np.stack(w, axis=1)
    assert np.max(abs(weights.sum(axis=1)-1)) < 1e-6
    wx, wy, wz = weights.transpose(2, 0, 1)
    dz = wz*charge[:, None]
    terms = (dz[:, None, None, :]*wx[:, :, None, None])*wy[:, None, :, None]
    return anchor, (abs(terms) > np.float32(2.3e-10)).reshape(len(x), 125)


def destinations(origin, dimensions):
    xyz = (origin[:, :, None]+OFFSETS) % dimensions[:, None]
    x, y, z = xyz.transpose(1, 0, 2)
    xy = x[:, :, None]*dimensions[1]+y[:, None, :]
    return (xy[:, :, :, None]*dimensions[2]+z[:, None, None, :]).reshape(len(origin), 125)


def counts(anchor, active, earlier):
    """Yield independent reduction domains. Halo overlap across tiles remains."""
    n = len(anchor)
    key = (anchor[:, 0]*GRID[1]+anchor[:, 1])*GRID[2]+anchor[:, 2]
    target = destinations(anchor, GRID)
    touches = target[active]
    global_cells = np.count_nonzero(np.bincount(touches))
    yield 'all', 'global', 1, n, global_cells, global_cells

    fresh = np.argsort(key, kind='stable')
    orders = [('fresh', fresh), ('topology', np.arange(n))]
    if earlier is not None:
        orders.append(('lag1000', earlier))
    for tag, order in orders:
        # Consecutive atoms sharing the anchor have identical offset -> cell maps.
        starts = np.r_[0, np.flatnonzero(np.diff(key[order]))+1]
        cells = np.logical_or.reduceat(active[order], starts, axis=0).sum(axis=1)
        yield tag, 'same_anchor', len(starts), np.diff(np.r_[starts, n]).max(), cells.sum(), cells.max()

        # Sort once by destination then segment. Adjacent pairs of 32-atom
        # segments also give contiguous 64- and 128-atom reduction domains.
        rank = np.empty(n, np.int32)
        rank[order] = np.arange(n)
        stride = 4*((n+127)//128)
        ids = np.sort((target*stride+(rank//32)[:, None])[active])
        for size in (32, 64, 128):
            ids = ids[np.r_[True, ids[1:] != ids[:-1]]]
            cells = np.bincount(ids % stride, minlength=(n+size-1)//size)
            assert len(cells) == (n+size-1)//size and cells.max() <= size*125
            yield tag, f'segment{size}', len(cells), size, len(ids), cells.max()
            ids //= 2
            stride //= 2

    for shape in TILES:
        tile = np.array(shape, np.int32)
        assert np.all(GRID % tile == 0) and np.all(tile+4 <= GRID)
        dims = GRID//tile
        ntiles = int(dims.prod())
        owner = np.ravel_multi_index((anchor//tile).T, dims).astype(np.int32)
        # A tile extends four cells forward in each axis. Because the
        # extended shape fits the box, wrapping is injective inside a tile.
        cap = int((tile+4).prod())
        local = destinations(anchor % tile, tile+4)
        keys = (owner[:, None]*cap+local)[active]
        cells = np.bincount(keys, minlength=ntiles*cap).reshape(ntiles, cap)
        used = np.count_nonzero(cells, axis=1)
        label = 'tile'+'x'.join(map(str, shape))
        yield 'fresh', label, ntiles, np.bincount(owner).max(), used.sum(), used.max()


HEADER = ('ordering domain frames groups_per_frame mean_atoms max_atoms '
          'mean_cells max_cells raw_deposits merged_deposits saved_pct').split()


def summarize(ordering, domain, values):
    groups, atoms, peak, raw, merged = np.array(values, np.int64).T
    total = groups.sum()
    return [ordering, domain, len(values), f'{groups.mean():.6f}', f'{8867*len(values)/total:.6f}',
            atoms.max(), f'{merged.sum()/total:.6f}', peak.max(), raw.sum(), merged.sum(),
            f'{100*(1-merged.sum()/raw.sum()):.6f}']


def analyze(out):
    """Counts pool whole frames. A deposit represents two global 32-bit adds.

    Assume one deposit per distinct (reduction domain, target) after merging.
    This ignores cancellations, capacity limits, sorting and synchronization.
    """
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    box, charge = read_inputs()
    with np.load(DIAG/'results/v15/held.npz') as data:
        x, seeds, steps = data['x'], data['seeds'], data['steps']
    assert x.shape == (20, 8867, 3) and np.isfinite(x).all()
    assert list(seeds) == list(range(101, 1011, 101)) and list(steps) == [250, 1250]
    all_rows = {}
    frames = []
    for i, seed in enumerate(seeds):
        earlier = None
        for j, step in enumerate(steps):
            anchor, active = stencil(x[2*i+j], box, charge)
            raw = active.sum()
            for tag, domain, groups, max_atoms, merged, max_cells in counts(anchor, active, earlier):
                if domain == 'global':
                    minimum = merged
                assert minimum <= merged <= raw
                row = [groups, max_atoms, max_cells, raw, merged]
                all_rows.setdefault((tag, domain), []).append(row)
                frames.append([seed, step, *summarize(tag, domain, [row])])
            earlier = np.argsort(np.ravel_multi_index(anchor.T, GRID), kind='stable')
    with (out/'collision_frames.csv').open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['seed', 'step', *HEADER])
        w.writerows(frames)
    with (out/'collisions.csv').open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(HEADER)
        for (tag, domain), rows in all_rows.items():
            w.writerow(summarize(tag, domain, rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    analyze(parser.parse_args().out)
