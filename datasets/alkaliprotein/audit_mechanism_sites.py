#!/usr/bin/env python3
"""Ask whether the four mechanism modules point at the residues that literature saw change.

Every comparison is a ranking check without any fitted weight. Labelled site sets with a
usable sequence or a published half-life are scored by the module that owns the chemistry.
Sources without a sequence, or without a site table, are counted and named rather than
dropped. Source tables under non-commercial licences are read from local copies only; the
written outputs carry aggregate numbers and site identifiers, not the tables themselves.
"""

import argparse
import csv
import io
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

from alkali_lability_score import lability_score, structure_factor
from mechanisms import m1_deamidation, m2_cleavage, m3_elimination

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
EXPANSION = REPO / "outputs/alkaliprotein/source-inputs/alkali_data_expansion_package.zip"
LU_ROOT = "alkali_data_expansion/chemical/"
DELMAR = REPO / "outputs/alkaliprotein/mechanism-library/extracted/delmar2019_data_s1.csv"
UNIPROT = REPO / "outputs/alkaliprotein/mechanism-library/uniprot-cache"
NGOME = HERE / "mechanism_library/data/ngome2015_s1_sites.csv"
SYDOW = HERE / "mechanism_library/data/sydow2014_sites.csv"
ANCHORS = HERE / "validation/physchem_anchors.json"
NIST_FASTA = (
    REPO
    / "outputs/alkali-mac-training/optimization-v2/source-review/niu2024-nistmab/nist_rm8671.fasta"
)
DATABASE = REPO / "outputs/alkaliprotein/local-v0.6.2-sequence-review"
LU_EXPOSURE = {"ph": 8.5, "temperature_c": 40}


def auc(positives, negatives):
    """Mann–Whitney probability that a positive outranks a negative; ties count half."""
    if not positives or not negatives:
        return None
    wins = sum((p > n) + 0.5 * (p == n) for p in positives for n in negatives)
    return wins / (len(positives) * len(negatives))


def grouped_auc(rows):
    """Pool only the positive/negative pairs that sit in the same protein."""
    groups = defaultdict(lambda: ([], []))
    for row in rows:
        groups[row["group"]][0 if row["label"] else 1].append(row["score"])
    wins = pairs = 0
    for positives, negatives in groups.values():
        for p in positives:
            for n in negatives:
                wins += (p > n) + 0.5 * (p == n)
                pairs += 1
    return (wins / pairs if pairs else None), pairs


def top_hits(rows, k=1):
    """Share of proteins whose k best-ranked candidates hold a positive, against chance."""
    groups = defaultdict(list)
    for row in rows:
        groups[row["group"]].append(row)
    hit = chance = proteins = 0
    for members in groups.values():
        if not any(m["label"] for m in members) or all(m["label"] for m in members):
            continue
        proteins += 1
        ordered = sorted(members, key=lambda m: -m["score"])
        take = min(k, len(members))
        cutoff = ordered[take - 1]["score"]
        above = [m for m in ordered if m["score"] > cutoff]
        tied = [m for m in ordered if m["score"] == cutoff]
        # Ties at the cutoff are drawn at random, so the hit is an expectation.
        slots = take - len(above)
        if any(m["label"] for m in above):
            hit += 1
        else:
            tied_pos = sum(m["label"] for m in tied)
            hit += 1 - math.comb(len(tied) - tied_pos, slots) / math.comb(len(tied), slots)
        positives = sum(m["label"] for m in members)
        chance += 1 - math.comb(len(members) - positives, take) / math.comb(len(members), take)
    if not proteins:
        return None
    return {
        "proteins": proteins,
        f"top{k}_hit": hit / proteins,
        f"top{k}_chance": chance / proteins,
    }


def spearman(xs, ys):
    def ranks(values):
        order = sorted(range(len(values)), key=values.__getitem__)
        out = [0.0] * len(values)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
                j += 1
            for k in range(i, j + 1):
                out[order[k]] = (i + j) / 2
            i = j + 1
        return out

    if len(xs) < 3:
        return None
    rx, ry = ranks(xs), ranks(ys)
    mx, my = mean(rx), mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry, strict=True))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else None


def summarize(rows, *, grouped=True):
    positives = [r["score"] for r in rows if r["label"]]
    negatives = [r["score"] for r in rows if not r["label"]]
    out = {
        "sites": len(rows),
        "positives": len(positives),
        "pooled_auc": auc(positives, negatives),
    }
    if grouped:
        within, pairs = grouped_auc(rows)
        out |= {"within_protein_auc": within, "within_protein_pairs": pairs}
        out |= top_hits(rows, 1) or {}
        out |= top_hits(rows, 3) or {}
    return out


def m1_site_scores(sequence, residue):
    result = m1_deamidation.score_sequence(sequence, exposure=LU_EXPOSURE)
    return {
        site["start"]: site["score"]
        for site in result.sites
        if site["residues"] == residue and site["rule"] == "robinson_pentapeptide"
    }


def _zip_rows(archive, name):
    return list(csv.DictReader(io.StringIO(archive.read(LU_ROOT + name).decode("utf-8-sig"))))


def lu_panel():
    """All Asn (deamidation) and Asp (isomerization) in the 131 Lu variable domains.

    Lu reported modified sites above 2 percentage points after pH 8.5, 40 °C, one week.
    An unreported site is not a measured zero, so the negatives here are unlabelled
    candidates. The reporting process can bias this contrast in either direction.
    """
    with ZipFile(EXPANSION) as archive:
        pairs = _zip_rows(archive, "lu2019_variable_sequence_pairs.csv")
        reported = _zip_rows(archive, "lu2019_high_pH_chemical_numeric.csv")
    domains = {(p["mab"], chain): p[chain] for p in pairs for chain in ("VH", "VL")}
    labels = {"deamidation": {}, "isomerization": {}}
    mismatched = []
    for row in reported:
        if row["endpoint"] not in labels or not row["sequence_position_1based"]:
            continue
        key = (row["mab"], row["chain"], int(row["sequence_position_1based"]))
        residue = "N" if row["endpoint"] == "deamidation" else "D"
        if domains[key[:2]][key[2] - 1] != residue:
            mismatched.append(row["record_id"])
            continue
        labels[row["endpoint"]][key] = float(row["target_value"])
    panels = {}
    for endpoint, residue in (("deamidation", "N"), ("isomerization", "D")):
        rows = []
        for (mab, chain), sequence in domains.items():
            for position, score in m1_site_scores(sequence, residue).items():
                key = (mab, chain, position)
                motif = sequence[position - 1 : position + 1]
                rows.append(
                    {
                        "group": mab,
                        "site": f"{mab}:{chain}{position}",
                        "motif": motif,
                        "score": score,
                        "label": key in labels[endpoint],
                        "value": labels[endpoint].get(key),
                    }
                )
        mabs = {k[0] for k in labels[endpoint]}
        assayed = [r for r in rows if r["group"] in mabs]
        hot = {"N": ("NG", "NS"), "D": ("DG", "DS")}[residue]
        motif_rows = [dict(r, score=float(r["motif"] in hot)) for r in rows]
        positives = [r for r in rows if r["label"]]
        panels[endpoint] = {
            "all_131_mabs": summarize(rows, grouped=False),
            "mabs_with_a_reported_site": summarize(assayed),
            "motif_baseline_all_mabs": summarize(motif_rows, grouped=False)
            | {"rule": f"{'/'.join(hot)} = 1 else 0"},
            "motif_baseline_mabs_with_a_reported_site": summarize(
                [r for r in motif_rows if r["group"] in mabs]
            ),
            "spearman_score_vs_reported_pp": spearman(
                [r["score"] for r in positives], [r["value"] for r in positives]
            ),
            "missed_positives": sorted(
                (r for r in positives if r["score"] < 5.0), key=lambda r: r["score"]
            ),
            "position_mismatches": mismatched,
        }
        panels[endpoint]["missed_positives"] = [
            {k: r[k] for k in ("site", "motif", "score", "value")}
            for r in panels[endpoint]["missed_positives"]
        ]
        panels[endpoint]["_rows"] = rows
    return panels


def delmar_panel():
    """Delmar 2019 Data S1: 971 Asn with binary labels at pH 8, 40 °C."""
    rows = []
    for record in csv.DictReader(DELMAR.open()):
        if (
            record["is_deam"] not in ("0", "1")
            or not record["robinson_pentapeptide_half_life_days"]
        ):
            continue
        days = float(record["robinson_pentapeptide_half_life_days"])
        distance = float(record["C_NAttackDistance"]) if record["C_NAttackDistance"] else None
        rows.append(
            {
                "label": record["is_deam"] == "1",
                "split": record["published_split"],
                "score": lability_score(days),
                # The table lacks the attack angle; assuming the ideal angle gives the
                # largest possible structure effect of the M1 distance term.
                "distance_score": lability_score(days * structure_factor(distance, 107.0))
                if distance
                else lability_score(days),
                "sasa": float(record["SASA"]),
                "neg_attack_distance": -distance if distance else None,
                "neg_hbonds": -float(record["NumH_bonds"]),
                "loop": float(record["LOOP"]),
                "ng": float(record["N+1"] == "G"),
            }
        )

    def evaluate(subset, field):
        usable = [r for r in subset if r[field] is not None]
        return auc(
            [r[field] for r in usable if r["label"]], [r[field] for r in usable if not r["label"]]
        )

    fields = {
        "m1_sequence_score": "score",
        "m1_sequence_plus_distance_ideal_angle": "distance_score",
        "reference_SASA": "sasa",
        "reference_short_attack_distance": "neg_attack_distance",
        "reference_fewer_hbonds": "neg_hbonds",
        "reference_loop": "loop",
        "reference_NG_only": "ng",
    }
    out = {"sites": len(rows), "positives": sum(r["label"] for r in rows)}
    for split in ("all", "validation"):
        subset = rows if split == "all" else [r for r in rows if r["split"] == "validation"]
        out[split] = {"sites": len(subset), "positives": sum(r["label"] for r in subset)} | {
            name: evaluate(subset, field) for name, field in fields.items()
        }
    return out


def uniprot(accession):
    path = UNIPROT / f"{accession}.fasta"
    if not path.exists():
        return None
    return "".join(line.strip() for line in path.open() if not line.startswith(">"))


def ngome_panel():
    rows, skipped = [], Counter()
    cache = {}
    for record in csv.DictReader(NGOME.open()):
        accession = record["uniprot_accession"]
        if not record["uniprot_position"]:
            skipped["no_uniprot_position"] += 1
            continue
        if accession not in cache:
            sequence = uniprot(accession)
            cache[accession] = (
                m1_site_scores(sequence, "N")
                if sequence and set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY")
                else None
            )
        scores = cache[accession]
        position = int(record["uniprot_position"])
        if scores is None:
            skipped["sequence_unavailable"] += 1
        elif position not in scores:
            skipped["position_not_asn_or_terminal"] += 1
        else:
            rows.append(
                {
                    "group": accession,
                    "site": f"{record['protein_id']}:{position}",
                    "score": scores[position],
                    "label": record["site_label"] == "positive",
                    "motif_hit": float(uniprot(accession)[position : position + 1] in ("G", "S")),
                }
            )
    seen = {}
    for row in rows:
        seen[row["site"]] = row
    rows = list(seen.values())
    motif = [dict(r, score=r["motif_hit"]) for r in rows]
    return summarize(rows) | {
        "motif_baseline_NG_NS": summarize(motif),
        "skipped": dict(skipped),
    }, rows


def nist_panel():
    sequences, name = {}, None
    for line in NIST_FASTA.open():
        if line.startswith(">"):
            name = "H" if "heavy" in line else "L"
            sequences[name] = ""
        else:
            sequences[name] += line.strip()
    anchor = json.loads(ANCHORS.read_text())["nistmab_deamidation"]
    scores = {chain: m1_site_scores(seq, "N") for chain, seq in sequences.items()}
    rows, mismatched = [], []
    for site in anchor["sites"]:
        chain, position = site["chain"], site["position"]
        if sequences[chain][position - 1 : position + 1] != site["dipeptide"]:
            mismatched.append(f"{chain}{position}")
            continue
        rows.append(
            {
                "group": "NISTmAb",
                "site": f"{chain}{position}{site['dipeptide']}",
                "score": scores[chain][position],
                "label": site["source_class"] == "T",
            }
        )
    ranked = sorted(rows, key=lambda r: -r["score"])
    return summarize(rows) | {
        "positives_rank": [
            (ranked.index(r) + 1, r["site"], round(r["score"], 2)) for r in rows if r["label"]
        ],
        "mismatched": mismatched,
    }


def yan_panel():
    """Yan 2018: four anonymised mAbs, motif pentapeptides and timed site abundances."""
    with ZipFile(EXPANSION) as archive:
        records = _zip_rows(archive, "yan2018_high_pH_deamidation_timepoints.csv")
    last = {}
    for record in records:
        if (
            record["is_unstressed_control"] == "True"
            or not record["derived_stress_minus_control_pp"]
        ):
            continue
        key = (record["construct_id"], record["site_label"], record["sequence_motif"])
        hours = float(record["duration_h"])
        if key not in last or hours > last[key][0]:
            last[key] = (hours, float(record["derived_stress_minus_control_pp"]))
    sites = []
    for (construct, label, motif), (hours, delta) in last.items():
        if len(motif) != 5 or motif[2] != "N":
            continue
        result = m1_deamidation.score_sequence(motif, exposure=LU_EXPOSURE)
        middle = [s for s in result.sites if s["start"] == 3]
        if middle:
            sites.append((construct, label, motif, hours, delta, middle[0]["score"]))
    return {
        "sites": len(sites),
        "spearman_m1_vs_final_delta_pp": spearman([s[5] for s in sites], [s[4] for s in sites]),
        "rows": [
            {
                "mab": s[0],
                "site": s[1],
                "motif": s[2],
                "hours": s[3],
                "delta_pp": s[4],
                "m1": round(s[5], 2),
            }
            for s in sorted(sites, key=lambda s: -s[4])
        ],
    }


def sydow_panel():
    """Sydow 2014 lists hotspots by motif only; rank the motif score against % change."""
    out = {}
    for residue in "ND":
        pairs = []
        for record in csv.DictReader(SYDOW.open()):
            motif = record["motif"]
            if record["residue"] != residue or len(motif) != 2 or not record["modified_percent"]:
                continue
            delta = float(record["modified_percent"]) - float(
                record["modified_percent_unstressed"] or 0
            )
            scores = m1_site_scores("G" + motif + "G", residue)
            if 2 in scores:
                pairs.append((scores[2], delta))
        out[residue] = {
            "sites": len(pairs),
            "spearman_successor_score_vs_delta": spearman(
                [p[0] for p in pairs], [p[1] for p in pairs]
            ),
        }
    return out


def cleavage_panel():
    """M2 at the one exact cleavage control that carries a sequence and a bond."""
    out = {}
    anchor = json.loads(ANCHORS.read_text())["vansv_cleavage"]
    sequence = anchor.get("sequence", "VANSV")
    exposure = {"ph": anchor.get("ph", 10), "temperature_c": anchor.get("temperature_c", 60)}
    result = m2_cleavage.score_sequence(sequence, exposure=exposure)
    best = defaultdict(float)
    for site in result.sites:
        if site["applied"]:
            best[(site["start"], site["end"])] = max(
                best[(site["start"], site["end"])], site["score"]
            )
    ranked = sorted(best.items(), key=lambda kv: -kv[1])
    out["vansv"] = {
        "exposure": exposure,
        "bond_scores": [
            {"bond": f"{sequence[a - 1]}{a}-{sequence[b - 1]}{b}", "score": s}
            for (a, b), s in ranked
        ],
        "unscored_bonds": len(sequence) - 1 - len(best),
        "observed_bond": "N3-S4",
    }
    # NISTmAb heavy chain at high pH: show where M2 would put cleavage, for review only.
    heavy = "".join(line.strip() for line in NIST_FASTA.read_text().split(">")[1].splitlines()[1:])
    result = m2_cleavage.score_sequence(heavy, exposure={"ph": 10, "temperature_c": 40})
    counts = Counter(s["rule"] for s in result.sites if s["applied"])
    hinge = heavy.find("EPKSCDKTHTCPPCP")
    top = sorted(
        {(s["start"], s["residues"], s["score"]) for s in result.sites if s["applied"]},
        key=lambda t: -t[2],
    )
    out["nistmab_heavy_chain_pH10"] = {
        "applied_rule_counts": dict(counts),
        "bonds_at_top_band": len([t for t in top if t[2] == top[0][2]]) if top else 0,
        "hinge_start": hinge + 1,
        "hinge_bonds_flagged": sorted(
            {
                f"{s['residues']}{s['start']}"
                for s in result.sites
                if s["applied"] and hinge <= s["start"] - 1 < hinge + 15
            }
        ),
        "note": "No site-resolved high-pH fragment table is available locally to score this list.",
    }
    return out


def racemization_panel():
    """Ovalbumin: three serines seen as D-Ser in crystals after alkali (JBC 2003)."""
    database = DATABASE
    observations = {
        o["observation_id"]: o for o in csv.DictReader((database / "observations.csv").open())
    }
    chains = defaultdict(list)
    for chain in csv.DictReader((database / "chains.csv").open()):
        chains[chain["construct_id"]].append(chain["sequence"])
    positions, sequence = set(), None
    for row in csv.DictReader((database / "site_measurements.csv").open()):
        site = json.loads(row["site_json"])
        if site.get("endpoint") != "serine_epimerization":
            continue
        observation = observations[row["observation_id"]]
        sequence = chains[observation["construct_id"]][0]
        positions.add(site["reported_position"])
    if not sequence:
        return {"status": "not_found"}
    result = m3_elimination.score_sequence(sequence, exposure={"ph": 13, "temperature_c": 25})
    serine = {s["start"]: s["score"] for s in result.sites if s["residues"] == "S" and s["applied"]}
    rows = [
        {"group": "ovalbumin", "site": f"S{p}", "score": s, "label": p in positions}
        for p, s in serine.items()
    ]
    check = {p: sequence[p - 1] for p in positions}
    return summarize(rows) | {
        "reported_positions": sorted(positions),
        "residue_at_reported_positions": check,
        "distinct_serine_scores": sorted({round(r["score"], 3) for r in rows}),
    }


def database_inventory():
    """Chain linkage by evidence grade. This does not verify site-to-chain mapping."""
    observations = {
        o["observation_id"]: o for o in csv.DictReader((DATABASE / "observations.csv").open())
    }
    has_sequence = defaultdict(bool)
    statuses = {
        r["construct_id"]: r["sequence_status"]
        for r in csv.DictReader((DATABASE / "constructs.csv").open())
    }
    for chain in csv.DictReader((DATABASE / "chains.csv").open()):
        has_sequence[chain["construct_id"]] |= bool(chain["sequence"])
    tally = defaultdict(Counter)
    for row in csv.DictReader((DATABASE / "site_measurements.csv").open()):
        site = json.loads(row["site_json"])
        observation = observations[row["observation_id"]]
        endpoint = site.get("endpoint", "unspecified")
        tally[endpoint]["rows"] += 1
        tally[endpoint]["with_sequence"] += has_sequence[observation["construct_id"]]
        tally[endpoint]["sequence_status:" + statuses[observation["construct_id"]]] += 1
        tally[endpoint]["studies:" + observation["study_id"]] += 1
    return {k: dict(v) for k, v in sorted(tally.items())}


def strip(value):
    if isinstance(value, dict):
        return {k: strip(v) for k, v in value.items() if not str(k).startswith("_")}
    if isinstance(value, float):
        return round(value, 4)
    if isinstance(value, list):
        return [strip(v) for v in value]
    if isinstance(value, tuple):
        return [strip(v) for v in value]
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, default=REPO / "outputs/alkaliprotein/mechanism-site-audit"
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    lu = lu_panel()
    ngome, ngome_rows = ngome_panel()
    summary = {
        "database_snapshot": DATABASE.name,
        "database_site_rows": database_inventory(),
        "deamidation": {
            "lu2019_131_mabs_pH8.5_40C_1wk": lu["deamidation"],
            "delmar2019_971_asn_pH8_40C": delmar_panel(),
            "ngome2015_literature_compilation": ngome,
            "nistmab_niu2024_pH8_40C": nist_panel(),
            "yan2018_4_mabs_pH8.5": yan_panel(),
            "sydow2014_motif_only": sydow_panel(),
        },
        "isomerization": {"lu2019_131_mabs_pH8.5_40C_1wk": lu["isomerization"]},
        "cleavage": cleavage_panel(),
        "racemization": {"ovalbumin_jbc2003": racemization_panel()},
        "oxidation": {
            "status": "no_site_table",
            "note": "Sankar 2018 site data exist only as figures; Lu S5B variants have no site.",
        },
    }
    (args.output / "summary.json").write_text(
        json.dumps(strip(summary), indent=2, ensure_ascii=False)
    )
    with (args.output / "lu_ranked_sites.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["endpoint", "mab", "site", "motif", "m1_score", "reported_pp"])
        for endpoint in ("deamidation", "isomerization"):
            for row in sorted(lu[endpoint]["_rows"], key=lambda r: (r["group"], -r["score"])):
                writer.writerow(
                    [
                        endpoint,
                        row["group"],
                        row["site"],
                        row["motif"],
                        round(row["score"], 3),
                        row["value"] or "",
                    ]
                )
    print(json.dumps(strip(summary), indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
