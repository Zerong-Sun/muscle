"""Map residue and peptide-bond alkali lability onto an open 0–10 score.

完全稳定对应 0，最不稳定对应 10。有限半衰期经过标定曲线后只落在开区间内。
Asn 使用 Robinson 五肽半衰期。Asp 借用相同邻居的 Asn 表做排序。Gln 在该排序上
再放慢十倍，这个倍数不是一张实测表。其余残基使用慢侧占位半衰期。

有坐标时，Asn、Asp 和 Gln 用侧链羰基碳到下一位主链氮的距离，以及羰基氧–碳–氮夹角，
缩短或保持有效半衰期。这是 Sydow 等报告的几何量，不是他们的决策树或 AUC。
NGOME 与 DeamiDATE 没有可复算的公开系数，不进入分数。

蛋白碱敏分是全部残基分数之和再除以残基数。不稳定残基越多，这个分数越高。
肽键不再加进去，因为键分由两侧残基分决定。

机制模块 M1（mechanisms/m1_deamidation.py）直接调用这里的打分，不另存一套系数。
"""

import math
from pathlib import Path

from alkali_deamidation_coefficient import load_model, sequence_half_life

SCORE_NAME = "碱敏分"
SCORE_CODE = "ALS"
STABLE_END = 0.0
UNSTABLE_END = 10.0
FAST_DAYS = 0.96
SLOW_DAYS = 455.0
FAST_SCORE = 9.0
SLOW_SCORE = 1.0
UNSPECIFIED_DAYS = 2000.0
GLN_SLOWDOWN = 10.0
ATTACK_ANGLE_DEG = 107.0
SCISSILE_MOTIFS = {"NG", "NS", "DG"}


def _curve_parameters():
    """Solve ALS(0.96 day) = 9 and ALS(455 day) = 1."""
    ratio = (UNSTABLE_END / SLOW_SCORE - 1) / (UNSTABLE_END / FAST_SCORE - 1)
    alpha = math.log(ratio) / math.log(SLOW_DAYS / FAST_DAYS)
    fast_term = UNSTABLE_END / FAST_SCORE - 1
    midpoint = FAST_DAYS / fast_term ** (1 / alpha)
    return alpha, midpoint


ALPHA, MIDPOINT_DAYS = _curve_parameters()


def lability_score(half_life_days):
    """Return the open-interval score for one positive half-life in days."""
    if isinstance(half_life_days, bool) or not isinstance(half_life_days, (int, float)):
        raise ValueError("Half-life must be a positive finite number of days")
    if not math.isfinite(half_life_days) or half_life_days <= 0:
        raise ValueError("Half-life must be a positive finite number of days")
    score = UNSTABLE_END / (1 + (half_life_days / MIDPOINT_DAYS) ** ALPHA)
    if not 0 < score < UNSTABLE_END:
        raise ValueError("Alkali lability score left the open interval")
    return score


def display_bfactor(score):
    """Round a score into the PDB B-factor field without landing on 0 or 10."""
    if not 0 < score < UNSTABLE_END:
        raise ValueError("Alkali lability score left the open interval")
    return min(9.99, max(0.01, round(score, 2)))


def _column_mean(successor):
    table = load_model()["half_life_days"]
    if any(successor not in row for row in table.values()):
        return None
    return sum(row[successor] for row in table.values()) / len(table)


def library_half_life(before, residue, after):
    """Return a half-life and the evidence label used to rank one residue."""
    if residue not in "NDQ" or before is None or after is None:
        return UNSPECIFIED_DAYS, "no_deamidation_or_isomerization_entry"
    days, basis = sequence_half_life(before, "N", after)
    if days is None:
        days = _column_mean(after)
        basis = "published_successor_column_mean" if days is not None else None
    if days is None:
        return UNSPECIFIED_DAYS, "successor_outside_published_table"
    if residue == "N":
        return days, basis
    if residue == "D":
        return days, f"asp_ranked_by_asn_{basis}"
    return days * GLN_SLOWDOWN, f"gln_tenfold_slower_than_asn_{basis}"


def structure_factor(distance_a, attack_angle_deg):
    """Reduce the half-life only when the approach is both close and well aimed.

    A long Cγ–N distance leaves the sequence half-life unchanged. A short distance
    contributes only when the carbonyl-oxygen / carbon / attacking-nitrogen angle is
    near 107 degrees. The factor stays inside (0.35, 1].
    """
    if not math.isfinite(distance_a) or distance_a <= 0:
        raise ValueError("Cγ–N distance must be positive")
    if not math.isfinite(attack_angle_deg) or not 0 <= attack_angle_deg <= 180:
        raise ValueError("Attack angle must be between 0 and 180 degrees")
    exponent = min(60.0, max(-60.0, (distance_a - 4.8) / 0.45))
    proximity = 1 / (1 + math.exp(exponent))
    aim = math.exp(-(((attack_angle_deg - ATTACK_ANGLE_DEG) / 35) ** 2))
    factor = 1 - 0.65 * proximity * aim
    if not 0.35 <= factor <= 1:
        raise ValueError("Structure factor left its documented range")
    return factor


def bond_score(left, right, motif):
    """Score the peptide bond without reaching either end of the scale."""
    if not (0 < left < UNSTABLE_END and 0 < right < UNSTABLE_END):
        raise ValueError("Bond scores require residue scores inside the open interval")
    score = max(left, right) if motif in SCISSILE_MOTIFS else (left + right) / 2
    if not 0 < score < UNSTABLE_END:
        raise ValueError("Bond score left the open interval")
    return score


def score_chain(sequence, geometry=None):
    """Score every residue and every peptide bond of one chain.

    `geometry` maps a 1-based residue position to a distance in angstroms and an
    attack angle in degrees. Missing geometry leaves the sequence score unchanged.
    """
    if not sequence or any(residue not in "ACDEFGHIKLMNPQRSTVWY" for residue in sequence):
        raise ValueError("Sequence must be a nonempty canonical protein chain")
    geometry = geometry or {}
    residues = []
    for index, residue in enumerate(sequence):
        before = sequence[index - 1] if index else None
        after = sequence[index + 1] if index + 1 < len(sequence) else None
        days, basis = library_half_life(before, residue, after)
        observed = geometry.get(index + 1) or {}
        factor = 1.0
        distance = observed.get("distance_a")
        angle = observed.get("attack_angle_deg")
        protection = observed.get("retardation_factor", 1.0)
        if not math.isfinite(protection) or protection < 1:
            raise ValueError("Retardation factor must be a finite value of at least 1")
        shielded = bool(observed.get("successor_nitrogen_bonded"))
        if distance is not None and angle is not None:
            # The succinimide needs that backbone nitrogen. If it already donates a
            # hydrogen bond, a short, well aimed approach does not speed the Asn up.
            factor = 1.0 if shielded else structure_factor(distance, angle)
            basis = f"{basis}+cgamma_n_distance_and_attack_angle"
        if protection != 1.0:
            basis = f"{basis}+published_helix_and_hydrogen_bond_retardation"
        sequence_score = lability_score(days)
        structure_score = lability_score(days * factor * protection)
        residues.append(
            {
                "position": index + 1,
                "residue": residue,
                "half_life_days": days,
                "structure_factor": factor,
                "retardation_factor": protection,
                "successor_nitrogen_bonded": shielded,
                "distance_a": distance,
                "attack_angle_deg": angle,
                "basis": basis,
                "sequence_score": sequence_score,
                "structure_score": structure_score,
            }
        )
    bonds = []
    for index in range(len(sequence) - 1):
        motif = sequence[index : index + 2]
        bonds.append(
            {
                "start": index + 1,
                "end": index + 2,
                "motif": motif,
                "sequence_score": bond_score(
                    residues[index]["sequence_score"],
                    residues[index + 1]["sequence_score"],
                    motif,
                ),
                "structure_score": bond_score(
                    residues[index]["structure_score"],
                    residues[index + 1]["structure_score"],
                    motif,
                ),
                "scissile_context": motif in SCISSILE_MOTIFS,
            }
        )
    return {"residues": residues, "bonds": bonds}


def protein_lability(scored, *, field="sequence_score"):
    """Normalize the residue-score sum by chain length.

    The result stays on the same open 0–10 scale. A longer chain does not score
    higher unless its residues are more labile. `field` selects the sequence-only
    score or the geometry-adjusted score.
    """
    if field not in {"sequence_score", "structure_score"}:
        raise ValueError("Protein score must use sequence_score or structure_score")
    rows = scored["residues"]
    if not rows:
        raise ValueError("Protein score requires at least one residue")
    values = [row[field] for row in rows]
    if any(not 0 < value < UNSTABLE_END for value in values):
        raise ValueError("Residue scores must stay inside the open interval")
    total = math.fsum(values)
    score = total / len(values)
    if not 0 < score < UNSTABLE_END:
        raise ValueError("Protein alkali lability score left the open interval")
    return {
        "field": field,
        "residue_count": len(values),
        "residue_sum": total,
        "protein_score": score,
        "max_residue_score": max(values),
    }


def protein_rate_sum(scored, *, contact_days=1.0):
    """Add the first-order rates of the residues a published rule reaches.

    Parallel reactions add rates, so this is the aggregation the chemistry asks
    for: `rate_sum_per_day` is how often any scored residue reacts, and
    `expected_events` is how many of them have reacted after `contact_days`.
    Residues on the placeholder half-life carry no published rate and are
    counted in `coverage` instead of being averaged in as if they were stable.
    Unlike `protein_lability`, neither number moves when inert residues are
    appended to the chain.
    """
    if not math.isfinite(contact_days) or contact_days <= 0:
        raise ValueError("Contact time must be a positive number of days")
    rows = scored["residues"]
    if not rows:
        raise ValueError("Rate sum requires at least one residue")
    covered = []
    for row in rows:
        if row["half_life_days"] == UNSPECIFIED_DAYS:
            continue
        days = row["half_life_days"] * row["structure_factor"] * row["retardation_factor"]
        if days <= 0:
            raise ValueError("Effective half-life must stay positive")
        covered.append(days)
    return {
        "residue_count": len(rows),
        "covered_units": len(covered),
        "coverage": len(covered) / len(rows),
        "rate_sum_per_day": math.fsum(math.log(2) / days for days in covered),
        "contact_days": contact_days,
        "expected_events": math.fsum(1 - 0.5 ** (contact_days / days) for days in covered),
    }


def _angle_degrees(origin, left, right):
    first = tuple(left[axis] - origin[axis] for axis in range(3))
    second = tuple(right[axis] - origin[axis] for axis in range(3))
    lengths = [math.sqrt(sum(value * value for value in vector)) for vector in (first, second)]
    if any(length == 0 for length in lengths):
        return None
    cosine = sum(a * b for a, b in zip(first, second, strict=True)) / (lengths[0] * lengths[1])
    cosine = min(1.0, max(-1.0, cosine))
    return math.degrees(math.acos(cosine))


def _distance(left, right):
    return math.sqrt(sum((left[axis] - right[axis]) ** 2 for axis in range(3)))


def geometry_from_chain(chain, sequence):
    """Read Cγ/Cδ–N distances and attack angles in label sequence order."""
    from Bio.PDB.Polypeptide import protein_letters_3to1

    located = {}
    for residue in chain:
        if residue.id[0] != " ":
            continue
        position = residue.id[1]
        if residue.resname not in protein_letters_3to1:
            continue
        located[position] = residue
    carbons = {"N": ("CG", ("OD1",)), "D": ("CG", ("OD1", "OD2")), "Q": ("CD", ("OE1",))}
    geometry = {}
    for position, residue_name in enumerate(sequence, 1):
        spec = carbons.get(residue_name)
        residue = located.get(position)
        nxt = located.get(position + 1)
        if spec is None or residue is None or nxt is None or "N" not in nxt:
            continue
        carbon, oxygens = spec
        if carbon not in residue or sequence[position - 1] != protein_letters_3to1[residue.resname]:
            continue
        origin = residue[carbon].coord
        angles = [
            _angle_degrees(origin, residue[name].coord, nxt["N"].coord)
            for name in oxygens
            if name in residue
        ]
        angles = [angle for angle in angles if angle is not None]
        if not angles:
            continue
        geometry[position] = {
            "distance_a": _distance(origin, nxt["N"].coord),
            "attack_angle_deg": min(angles, key=lambda angle: abs(angle - ATTACK_ANGLE_DEG)),
        }
    return geometry


def _atom_lines(chain, scores_by_position):
    serial = 1
    lines = [
        "REMARK   4 ALKALI LABILITY SCORE",
        "REMARK   4 0 = FULLY STABLE AND 10 = MOST UNSTABLE, BUT VALUES STAY INSIDE (0, 10).",
    ]
    for residue in chain:
        if residue.id[0] != " " or residue.id[1] not in scores_by_position:
            continue
        bfactor = display_bfactor(scores_by_position[residue.id[1]])
        for atom in residue.get_unpacked_list():
            name = atom.name
            if len(name) < 4:
                name = f" {name:<3}"
            element = (atom.element or name.strip()[:1]).rjust(2)
            lines.append(
                f"ATOM  {serial:5d} {name} {residue.resname:>3} {chain.id}"
                f"{residue.id[1]:4d}    {atom.coord[0]:8.3f}{atom.coord[1]:8.3f}"
                f"{atom.coord[2]:8.3f}{1.00:6.2f}{bfactor:6.2f}          {element}"
            )
            serial += 1
    lines.append("END")
    return lines


def write_scored_pdb(chain, sequence, scored, path, *, mode):
    """Write one chain with either residue scores or outgoing peptide-bond scores."""
    if mode == "residue":
        selected = {row["position"]: row["structure_score"] for row in scored["residues"]}
    elif mode == "bond":
        selected = {row["start"]: row["structure_score"] for row in scored["bonds"]}
        selected[len(sequence)] = scored["residues"][-1]["structure_score"]
    else:
        raise ValueError("mode must be residue or bond")
    path = Path(path)
    path.write_text("\n".join(_atom_lines(chain, selected)) + "\n", encoding="utf-8")
    return path
