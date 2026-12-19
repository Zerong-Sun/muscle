"""Structural quality and matched-score audit for the fixed synthetic 181 archive."""

import csv
import json
from itertools import product

import numpy as np
from Bio.Data.PDBData import residue_sasa_scales
from Bio.PDB import PDBParser, ShrakeRupley, Superimposer
from Bio.SeqUtils import seq1
from ch1_stage2_review import BASE, NOM, OUT, digest, save, write_table
from ch1_stage2_screen import MODULES, SCENARIOS, WINDOW
from ch1_stage2_template import TEMPLATES, WORK, read_panel
from mechanisms import score_construct
from mechanisms.coordinator import _covered_units

CONTRASTS = ("D6Q", "Q11L", "R7E")
POSITIONS = (6, 7, 10, 11, 38, 78, 81)
PARSER = PDBParser(QUIET=True)


def verify_chain(chain, reference):
    residues = list(chain)
    if [r.id[1] for r in residues] != list(range(1, len(reference) + 1)) or (
        seq1("".join(r.resname for r in residues)) != reference
    ):
        raise ValueError("Unexpected chain sequence or numbering")
    if not all(all(atom in r for atom in ("N", "CA", "C", "O")) for r in residues):
        raise ValueError("Partial backbone")


def rmsd(left, right, positions):
    sup = Superimposer()
    sup.set_atoms([left[n]["CA"] for n in positions], [right[n]["CA"] for n in positions])
    return float(sup.rms)


def read_prediction(tag, index):
    if tag not in ("ref181_mono", "ref181_fab", *(f"contrast_{n}" for n in CONTRASTS)):
        raise ValueError(tag)
    branch = "contrasts" if tag.startswith("contrast_") else tag
    path = BASE / f"boltz_results_{branch}/predictions" / tag
    stem = f"{tag}_model_{index}"
    pdb = path / f"{stem}.pdb"
    model = PARSER.get_structure(tag, pdb)[0]
    conf = json.loads((path / f"confidence_{stem}.json").read_text())
    with np.load(path / f"plddt_{stem}.npz", allow_pickle=False) as data:
        p = data["plddt"]
    with np.load(path / f"pae_{stem}.npz", allow_pickle=False) as data:
        pae = data["pae"]
    size = 674 if tag == "ref181_fab" else 240
    if (
        p.shape != (size,)
        or pae.shape != (size, size)
        or not np.isfinite(pae).all()
        or not np.isfinite(p).all()
        or p.min() < 0
        or p.max() > 1
        or pae.min() < 0
        or not np.allclose([r["CA"].bfactor for r in model.get_residues()], 100 * p, atol=0.011)
    ):
        raise ValueError("Confidence indexing")
    return model, conf, p, pae


def fixed_sequence(name):
    parent = read_panel()[0]
    if name == "parent":
        return parent
    if name not in CONTRASTS:
        raise ValueError(name)
    pos = int(name[1:-1]) - 1
    if parent[pos] != name[0]:
        raise ValueError("Mismatched control")
    return parent[:pos] + name[-1] + parent[pos + 1 :]


def audit_support():
    parent = read_panel()[0]
    with (OUT / "comparators.csv").open() as f:
        rows = list(csv.DictReader(f))
    with (OUT / "max_sensitivity.csv").open() as f:
        rows.extend(csv.DictReader(f))
    wt = score_construct(parent, exposure=SCENARIOS[NOM])
    comparisons = []
    for row in rows:
        name = row["change"]
        pos = int(row["position"]) - 1
        if name[0] != parent[pos] or pos + 1 not in POSITIONS:
            raise ValueError("Unexpected comparison")
        change = parent[:pos] + name[-1] + parent[pos + 1 :]
        result = score_construct(change, exposure=SCENARIOS[NOM])
        for key in MODULES:
            a, b = (x["modules"][key] for x in (wt, result))
            common = _covered_units(a["sites"]) & _covered_units(b["sites"])
            first, second = (x["unit_scores"] for x in (a, b))
            if len(first) != len(second):
                raise ValueError("Denominator mismatch")
            idx = set(range(1, len(first) + 1))
            common_effect = sum(second[n - 1] - first[n - 1] for n in common) / len(first)
            other_effect = sum(second[n - 1] - first[n - 1] for n in idx - common) / len(first)
            delta = float(row[key + "_delta"])
            if abs(common_effect + other_effect - delta) > 1e-10:
                raise ValueError("Unreconciled support")
            comparisons.append(
                dict(
                    change=name,
                    module=key,
                    denominator=len(first),
                    common_n=len(common),
                    common_contribution=common_effect,
                    other_contribution=other_effect,
                    total_delta=delta,
                )
            )
    write_table("support_decomposition.csv", comparisons)


def monomers(labels=("parent", *CONTRASTS)):
    results = {}
    structures = {}
    sites = []
    geometry = {}
    decomposition = []
    for name in labels:
        tag = "ref181_mono" if name == "parent" else "contrast_" + name
        structures[name] = []
        stats = []
        seq = fixed_sequence(name)
        for i in range(2):
            model, conf, p, pae = read_prediction(tag, i)
            chain = model["A"]
            verify_chain(chain, seq)
            structures[name].append(chain)
            sr = ShrakeRupley(n_points=300)
            sr.compute(chain, level="R")
            geo = score_construct(seq, exposure=SCENARIOS[NOM], chain=chain)
            geometry[name, i] = np.array(geo["modules"]["M1"]["unit_scores"])
            values = {k: geo["modules"][k]["protein_score"] for k in MODULES}
            lengths = [float(chain[n]["C"] - chain[n + 1]["N"]) for n in range(1, 240)]
            rows = [list(range(4, 109)), list(range(109, 240))]
            stats.append(
                dict(
                    model=i,
                    ptm=conf["ptm"],
                    mean_plddt=float(p.mean()),
                    window_mean_plddt=float(p[4:109].mean()),
                    window_min_plddt=float(p[4:109].min()),
                    all_median_pae=float(np.median(pae)),
                    window_median_pae=float(np.median(pae[4:109, 4:109])),
                    window_tail_pae=float(
                        np.median(
                            np.concatenate(
                                (pae[np.ix_(*rows)].ravel(), pae[np.ix_(*rows[::-1])].ravel())
                            )
                        )
                    ),
                    cn_length_min=min(lengths),
                    cn_length_max=max(lengths),
                    **values,
                    max_score=geo["chemical_prior"]["score"],
                )
            )
            for n in POSITIONS:
                r = chain[n]
                sites.append(
                    dict(
                        reference=name,
                        model=i,
                        position=n,
                        plddt=float(p[n - 1]),
                        sasa_A2=r.sasa,
                        relative_sasa=r.sasa / residue_sasa_scales["Wilke"][r.resname],
                    )
                )
        a, b = structures[name]
        for variant_idx, ref_idx in product(range(2), repeat=2):
            effect = geometry[name, variant_idx] - geometry["parent", ref_idx]
            common = np.arange(1, 241)
            region = (common >= 5) & (common <= 109)
            local = float(effect[region].sum()) / 240
            outside = float(effect[~region].sum()) / 240
            decomposition.append(
                dict(
                    reference=name,
                    model=variant_idx,
                    parent_model=ref_idx,
                    M1_window_contribution=local,
                    M1_outside_contribution=outside,
                    M1_full_delta=local + outside,
                )
            )
        ref = structures["parent"]
        results[name] = dict(
            samples=stats,
            within_window_rmsd=rmsd(a, b, WINDOW),
            within_chain_rmsd=rmsd(a, b, range(1, 241)),
            window_to_reference_rmsd=[
                rmsd(left, right, WINDOW) for left, right in product((a, b), ref)
            ],
            M1_all_pair_deltas=[
                s["M1"] - t["M1"]
                for s, t in product(
                    stats, results["parent"]["samples"] if name != "parent" else stats
                )
            ],
        )
    templates = {}
    for t in TEMPLATES:
        tem = PARSER.get_structure(t, WORK / f"{t}_tpr_projection.pdb")[0]["A"]
        templates[t] = [rmsd(c, tem, WINDOW) for c in structures["parent"]]
    results["template_to_reference_window_rmsd"] = templates
    write_table("geometry_deltas.csv", decomposition)
    write_table("exposure.csv", sites)
    save("monomer_comparison.json", results)
    return results


def complex_quality():
    """Check pose repeatability and the correct pairs, independently of Fab self-contact."""
    ref = BASE / "compute/1N8Z.pdb"
    if digest(ref) != "ed934d36503335c6764b08880f9e50933d99eb13b9bf145339cfcaee150eb21e":
        raise ValueError("Expected 1N8Z reference")
    seqres = ref.read_text().splitlines()
    fab = [
        seq1(
            "".join(
                "".join(line[19:].split())
                for line in seqres
                if line.startswith("SEQRES") and line[11] == k
            )
        )
        for k in "AB"
    ]
    samples = []
    contacts = {cutoff: [] for cutoff in (4, 5, 6, 8)}
    sites = []
    for i in range(2):
        model, conf, _, pae = read_prediction("ref181_fab", i)
        for key, refseq in zip("ABC", (fixed_sequence("parent"), *fab), strict=True):
            verify_chain(model[key], refseq)
        pairs = conf["pair_chains_iptm"]
        stats = {"sample": i, "global_iptm": conf["iptm"], "pair_iptm": pairs}
        contact_sets = {cutoff: set() for cutoff in contacts}
        for key, offset, end in (("B", 240, 454), ("C", 454, 674)):
            block = np.concatenate([pae[4:109, offset:end].ravel(), pae[offset:end, 4:109].ravel()])
            stats[f"window_vs_{key}_median_pae"] = float(np.median(block))
            stats[f"window_vs_{key}_q05_pae"] = float(np.quantile(block, 0.05))
            atoms = list(model[key].get_atoms())
            xyz = np.array([a.coord for a in atoms])
            for pos in WINDOW:
                points = np.array([a.coord for a in model["A"][pos]])
                distances = np.sqrt(((points[:, None, :] - xyz[None, :, :]) ** 2).sum(-1)).min(0)
                if pos in POSITIONS:
                    sites.append(
                        dict(
                            sample=i,
                            position=pos,
                            partner=key,
                            min_distance_A=float(distances.min()),
                        )
                    )
                for cutoff, hits in contact_sets.items():
                    for index in np.flatnonzero(distances <= cutoff):
                        hits.add((pos, key, atoms[index].parent.id[1]))
        for cutoff, hits in contact_sets.items():
            contacts[cutoff].append(hits)
        hit = contact_sets[5]
        stats["contact_pairs_5A"] = len(hit)
        stats["window_positions_5A"] = len({h[0] for h in hit})
        stats["reviewed_positions_5A"] = sorted({h[0] for h in hit if h[0] in POSITIONS})
        samples.append(stats)
    shared = len(set.intersection(*contacts[5]))
    union = len(set.union(*contacts[5]))
    results = {
        "samples": samples,
        "contact_sensitivity": {
            str(c): {"sample_counts": list(map(len, pair)), "shared": len(set.intersection(*pair))}
            for c, pair in contacts.items()
        },
        "shared_contact_pairs": shared,
        "union_contact_pairs": union,
        "contact_pair_jaccard": shared / union if union else None,
        "matched_experimental_fab_lot": False,
        "binding_ddg": None,
    }
    save("fab_quality.json", results)
    write_table("fab_exploratory_distances.csv", sites)
    return results


if __name__ == "__main__":
    audit_support()
    monomers()
    complex_quality()
