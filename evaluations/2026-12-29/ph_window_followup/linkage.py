"""Re-check identity, physical evidence and independence against the original snapshot."""

import csv
import hashlib
import json
import math
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
R = HERE.parent / "ph_window_runs"
PREV = ROOT / "outputs/properties/ph_window/2026-12-29"
K = "10.1016/j.ijbiomac.2026.152614"
S = "Siegmund_2025"
H = "Hong_2025"
KEYS = ("identity", "gradient", "recovery", "review")


def verify(condition, label):
    if not condition:
        raise ValueError(label)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        result = list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))
    verify(all(None not in r and None not in r.values() for r in result), str(path))
    return result


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def old_db():
    path = PREV / "ph_window.sqlite"
    report = json.loads((R / "archive/local_audit.json").read_text())
    verify(sha(path) == report["verified"]["databases"][path.name]["sha256"], "original snapshot")
    db = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    return db


def norm(s):
    return str(s).strip().lower().removeprefix("https://doi.org/").removeprefix("doi:")


def old_pool(folder):
    with closing(old_db()) as db:
        a = [dict(r) for r in db.execute("SELECT * FROM a_registry")]
        d = [dict(r) for r in db.execute("SELECT * FROM d_return_review")]
        prior = {
            (r["study"], r["material"]): r["identity_level"]
            for r in db.execute("SELECT * FROM h_identity")
        }
        previous = {
            r[0]
            for r in db.execute(
                "SELECT record_id FROM h_split_manifest WHERE evaluation='new_parent'"
            )
        }
    source = read(HERE / "identity/identity.csv")
    ids = {(r["study"], r["material"]): r for r in source}
    verify(
        len(ids) == len(source) == len(prior) == 102 and prior.keys() == ids.keys(),
        "identity coverage",
    )
    linked = []
    for r in a + d:
        study = r["study"]
        key = (study, r["material"])
        item = ids[key]
        tier = item["identity"]
        verify(tier in ("chain", "entity", "reference", "unknown"), "identity category")
        secondary = ""
        if study in (S, H):
            pk = r["reference_id"] + "@" + r["exposure_ph"]
            group = pk
            ok_y = int(r["recovery_usable"])
            ok_c = int(r["composition_usable"])
            for tag, col in [(ok_y, "recovery_pct"), (ok_c, "post_composition_pct")]:
                verify(not tag or 0 <= float(r[col]) <= 100, "return QC")
            count = ok_y + ok_c
            sig = (
                "|".join(
                    (
                        "post_return",
                        r["fraction"],
                        r["recovery_method"],
                        "yield",
                        r["reference_kind"],
                        "%",
                    )
                )
                if ok_y
                else ""
            )
            secondary = (
                "|".join(
                    ("post_return", r["fraction"], "SEC", r["composition"], "post_SEC_total", "%")
                )
                if ok_c
                else ""
            )
            control = r["reference_id"]
            traj = control
            physical = "|".join([study, r["source_locator"], pk])
            ph = r["exposure_ph"]
            doi = {S: "10.1080/19420862.2025.2553622", H: "10.3390/ph18121846"}[study]
        else:
            pk = r["record_id"]
            group = r["group_id"]
            sig = "|".join(
                r[k] for k in ("stage", "method", "endpoint", "denominator", "unit", "site")
            )
            ok_y = ok_c = 0
            count = int(r["value"] != "" and math.isfinite(float(r["value"])))
            control = r["reference_id"]
            traj = r["series_id"]
            physical = "|".join([r["source_path"], r["source_row_key"]])
            ph = r["ph"]
            doi = norm(study)
        admission = "excluded"
        if tier != "chain":
            reason = "not_complete_chain"
        elif study == K:
            verify(
                r["rights"] == "https://creativecommons.org/licenses/by/4.0/"
                and r["quality"] == "reported"
                and r["linkage"] == "documented_split"
                and r["method"] in ("HP-SEC", "LC-MS/MS")
                and r["comparable"] == "1"
                and r["hours"]
                and r["temperature_c"]
                and count
                and 0 <= float(r["value"]) <= 100,
                "Kronsbein audit",
            )
            admission = "same_product_panel"
            reason = "single_product_multistress;source_channel_only"
        elif study == S:
            verify("BY-NC" in r["licence"] and r["hours"] and r["return_ph"], "Siegmund provenance")
            admission = "nc_fixed_process"
            reason = "noncommercial;no_exact_return_clock;shared_Fc"
        else:
            reason = "outside_comparable_panel:" + r.get("gate_reason", "unverified")
        block = item["parent_group"]
        if study in (S, K, H):
            verify(block == "IgG_related", "shared Fc linkage")
        linked.append(
            dict(
                record_id=pk,
                group_id=group,
                study=study,
                doi=doi,
                material=r["material"],
                prior=prior[key],
                identity=tier,
                block=block,
                trajectory=traj,
                control_id=control,
                physical_reading=physical,
                secondary=secondary,
                signature=sig,
                ph=ph,
                usable_readings=count,
                recovery_ok=ok_y,
                composition_ok=ok_c,
                joint=ok_y * ok_c,
                multi_site=int("+" in r.get("site", "")),
                admission=admission,
                reason=reason,
                measurement_increment=0,
            )
        )
    verify(
        len(linked) == len(previous) == 3977 and {r["record_id"] for r in linked} == previous,
        "manifest not equivalent to H",
    )
    verify(len({r["physical_reading"] for r in linked}) == len(linked), "physical key collision")
    links = {
        r["old_id"]: r
        for r in read(HERE / "identity/record_links.csv")
        if r["origin"] in ("A", "D")
    }
    verify(set(links) == previous, "prior links missing")
    for r in linked:
        verify(
            all(r[c] == links[r["record_id"]][c] for c in ["study", "material", "identity"])
            and r["block"] == links[r["record_id"]]["parent_group"],
            "old join",
        )
    audit_panel(a, linked, folder)
    return linked


def audit_panel(a, linked, folder):
    krows = [r for r in a if r["study"] == K]
    runs = {}
    for r in krows:
        raw = json.loads(r["context_json"])
        p = tuple(raw[col] for col in ("lux", "glucose_m", "tbhp_pct"))
        attrs = (float(r["ph"]), float(r["temperature_c"]), float(r["hours"]), p)
        verify(runs.setdefault(r["group_id"], attrs) == attrs, "run changed")
    alkaline = [v for v in runs.values() if v[0] >= 8]
    shared = {v[1:] for v in alkaline if v[0] == 8} & {v[1:] for v in alkaline if v[0] == 9}
    verify((len(runs), len(alkaline), len(shared)) == (48, 16, 0), "shared background changed")
    kcounts = Counter(r["group_id"] for r in krows)
    verify(set(kcounts.values()) == {74}, "Kronsbein panel width")
    verify(
        len({(r["group_id"], r["endpoint"], r["method"], r["site"]) for r in krows}) == len(krows),
        "repeated K readout",
    )
    metrics = []
    for study in (S, K):
        for side in ("acid", "base", "both"):
            b = [
                r
                for r in linked
                if r["study"] == study
                and (
                    side == "both"
                    or (side == "acid" and float(r["ph"]) <= 6)
                    or (side == "base" and float(r["ph"]) >= 8)
                )
            ]
            verify(all(r["identity"] == "chain" for r in b), "unconfirmed chain " + study)
            metrics.append(
                dict(
                    study=study,
                    scope=side,
                    entities=len({r["material"] for r in b}),
                    groups=len({r["group_id"] for r in b}),
                    usable_readouts=sum(r["usable_readings"] for r in b),
                    joint_pairs=sum(r["joint"] for r in b),
                    recovery_usable=sum(r["recovery_ok"] for r in b),
                    composition_usable=sum(r["composition_ok"] for r in b),
                    multi_site_channels=sum(r["multi_site"] for r in b),
                    new_observations=0,
                    use=b[0]["admission"],
                )
            )
    save(folder / "reclassified.csv", metrics)
