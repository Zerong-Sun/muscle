"""Join a frozen training snapshot with independently checksummed feature assets."""

import argparse
import json
from collections import Counter
from os.path import relpath
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from build_dataset import canonical, digest
from build_report_views import write_table
from mac_training_predicted_cache import core_geometry_role
from mac_training_views import FEATURE_FIELDS, feature_row, flag, index, read_csv, sequence_features
from verify_dataset import require


def checked_table(directory, manifest, filename):
    path = directory / filename
    info = manifest["tables"][filename]
    require(digest(path) == info["sha256"], f"{path}: frozen table changed")
    rows = read_csv(path)
    require(len(rows) == info["rows"], f"{path}: frozen row count changed")
    return rows


def structure_caches(directory, mapping, kinds=("quality", "geometry")):
    assets = {}
    for name in kinds:
        path = directory / f"structure_{name}.npz"
        meta = json.loads(path.with_suffix(".npz.json").read_text(encoding="utf-8"))
        require(digest(path) == meta["npz_sha256"], f"{path}: structure cache changed")
        with np.load(path, allow_pickle=False) as store:
            vectors = store["embeddings"]
            keys = store["construct_id"].tolist()
            require(
                len(set(keys)) == len(keys) and set(keys) == set(mapping),
                f"{path}: construct coverage differs from reference mapping",
            )
            require(
                vectors.shape == (len(keys), len(meta["feature_names"]))
                and len(meta["feature_names"]) == len(set(meta["feature_names"]))
                and vectors.dtype == np.float32
                and np.isfinite(vectors).all(),
                f"{path}: invalid structure feature values",
            )
        assets[name] = path, meta, {key: i for i, key in enumerate(keys)}, vectors
    return assets


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verified_coordinates(pdb, expected, structure_dir, fallback, frozen):
    paths = (
        frozen.get((pdb, expected)),
        structure_dir / "mmcif" / f"{pdb}.cif",
        fallback / "mmcif" / f"{pdb}.cif",
    )
    match = next(
        (path for path in paths if path and path.is_file() and digest(path) == expected), None
    )
    require(match is not None, f"{pdb}: matching coordinate bytes are unavailable")
    return match


def checked_formal_sources(directory, views, manifest, catalogue, mapping, known_hashes):
    status_path = directory / "structure_feature_status.json"
    source_path = directory / "structure_feature_sources.csv"
    replay_path = directory / "structure_replay.json"
    status = read_json(status_path)
    bindings = {
        "views_manifest_sha256": digest(views / "views_manifest.json"),
        "experimental_catalogue_sha256": digest(catalogue),
        "source_manifest_sha256": digest(source_path),
        "replay_manifest_sha256": digest(replay_path),
    }
    require(
        all(status[key] == value for key, value in bindings.items()),
        "Formal structure cache does not match the requested sources",
    )
    replay = read_json(replay_path)
    require(
        (directory / replay["views"]).resolve() == views.resolve()
        and (directory / replay["experimental"]).resolve() == catalogue.parent.resolve(),
        "Formal structure replay uses different input directories",
    )
    sources = read_csv(source_path)
    experimental = index(
        [row for row in sources if row["source"] == "experimental"], "construct_id"
    )
    require(
        experimental.keys() == mapping.keys()
        and len(experimental) == sum(row["source"] == "experimental" for row in sources),
        "Formal cache experimental references differ from the native catalogue",
    )
    for cid, row in experimental.items():
        require(
            row["role"] == "geometry_available"
            and row["sequence_sha256"] == mapping[cid]["assayed_chain_sha256"]
            and row["coordinate_sha256"] == mapping[cid]["coordinates_sha256"],
            f"{cid}: formal cache changed a native reference",
        )
    loaded = {}
    for task in replay["predictions"]:
        pilot_dir = directory / task["pilot_directory"]
        pilot_path = pilot_dir / "pilot_results.json"
        if pilot_path not in loaded:
            loaded[pilot_path] = read_json(pilot_path)
        pilot = loaded[pilot_path]
        require(
            pilot["snapshot_manifest_sha256"] == manifest["snapshot_manifest_sha256"],
            f"{pilot_path}: formal structure input uses a different assay snapshot",
        )
        (prediction,) = [row for row in pilot["tasks"] if row["task"] == task["task"]]
        qc_path = directory / task["qc_report"]
        core_path = directory / task["core_report"] if task["core_report"] else None
        coord_path = pilot_dir / task["task"] / "unrelaxed.pdb"
        confidence = pilot_dir / task["task"] / "confidence.json"
        qc = read_json(qc_path)
        cid, sha = prediction["construct_id"], prediction["sequence_sha256"]
        require(
            (cid, sha) in known_hashes
            and sha == qc["sequence_sha256"]
            and digest(coord_path)
            == qc["coordinate_sha256"]
            == prediction["artifacts_sha256"]["unrelaxed.pdb"]
            and digest(confidence)
            == qc["confidence_json_sha256"]
            == prediction["artifacts_sha256"]["confidence.json"],
            f"{cid}: prediction artifacts differ from checked assay or quality report",
        )
        if cid in mapping:
            role = "experimental_reference_preferred"
        elif core_path:
            core = read_json(core_path)
            require(
                core["views_manifest_sha256"] == bindings["views_manifest_sha256"]
                and core["pilot_results_sha256"] == digest(pilot_path)
                and core["tasks"][task["task"]]["construct_id"] == cid,
                f"{cid}: core geometry evidence differs from prediction",
            )
            role = core_geometry_role(core, task["task"], prediction["residues"])
        else:
            role = (
                "geometry_available"
                if qc["geometry_at_plddt_70"] is not None
                else "insufficient_confidence"
            )
        source = {
            "construct_id": cid,
            "source": "af2_public_seed_msa",
            "role": role,
            "sequence_sha256": sha,
            "coordinate_sha256": qc["coordinate_sha256"],
            "qc_sha256": digest(qc_path),
            "core_report_sha256": digest(core_path) if core_path else "",
        }
        require(source in sources, f"{cid}: replay is missing from the formal source manifest")
        sources.remove(source)
        yield source, task["task"], coord_path, qc
    require(len(sources) == len(experimental), "Formal source manifest has unreplayed rows")


def formal_features(directory, views, manifest, catalogue, mapping, native_caches, known_hashes):
    selected = {cid: (row, row["pdb_id"], None) for cid, row in mapping.items()}
    evidence = []
    unavailable = {}
    for source, task, coordinates, qc in checked_formal_sources(
        directory,
        views,
        manifest,
        catalogue,
        mapping,
        known_hashes,
    ):
        cid = source["construct_id"]
        if source["role"] == "geometry_available":
            require(cid not in selected, f"{cid}: duplicate formal model feature")
            selected[cid] = source, task, qc
        else:
            unavailable[cid] = source["role"]
        evidence.append((source, task, coordinates))
    caches = structure_caches(directory, selected, ("quality", "geometry", "source"))
    status = read_json(directory / "structure_feature_status.json")
    require(
        status["available_constructs"] == len(selected)
        and status["new_af2_constructs"] == len(selected) - len(mapping),
        "Formal cache counts differ from selected reference and prediction rows",
    )
    for name, (_, meta, cache_index, matrix) in caches.items():
        require(
            all(status[key] == value for key, value in meta["provenance"].items()),
            f"Formal structure {name} sidecar does not match the status manifest",
        )
        for cid, (_, _, qc) in selected.items():
            if name == "source":
                require(meta["feature_names"] == ["predicted_source"], "Unexpected source feature")
                expected = [int(qc is not None)]
            elif qc is None:
                _, native_meta, native_index, native_matrix = native_caches[name]
                require(
                    native_meta["feature_names"] == meta["feature_names"],
                    "Formal native feature names changed",
                )
                expected = native_matrix[native_index[cid]]
            else:
                values = qc["geometry_at_plddt_70"][
                    "quality_after_masking"
                    if name == "quality"
                    else "contact_and_masked_chain_sasa_features"
                ]
                expected = [values[field] for field in meta["feature_names"]]
            require(
                np.array_equal(matrix[cache_index[cid]], np.asarray(expected, dtype=np.float32)),
                f"{cid}: formal {name} vector differs from its verified input",
            )
    return selected, caches, evidence, unavailable


def inventory(root, embedding_metadata, native_structure=None, formal_structure_cache=None):
    views = root / "views"
    manifest_path = views / "views_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    observations = checked_table(views, manifest, "observations.csv")
    constructs = checked_table(views, manifest, "constructs.csv")
    frozen_features = checked_table(views, manifest, "feature_manifest.csv")
    eligible = {row["construct_id"] for row in observations if row["model_eligible"] == "true"}
    chains = [
        chain
        for row in constructs
        if row["construct_id"] in eligible
        for chain in json.loads(row["chains_json"])
    ]
    rows = sequence_features({"chains": chains}, eligible, embedding_metadata, root)
    known_hashes = {(row["construct_id"], row["sequence_sha256"]) for row in chains}
    chain_counts = Counter(row["construct_id"] for row in chains)
    single_chain_ids = {
        (row["construct_id"], row["sequence_sha256"]): row["chain_id"]
        for row in chains
        if chain_counts[row["construct_id"]] == 1
    }

    # The original evidence bundle records observation-specific structure relations,
    # including coordinates from a stress-treated sample used only as provenance.
    coordinate_paths = {}
    for row in frozen_features:
        if row["feature_kind"] != "structure_chain_mapping":
            continue
        location = (views / row["cache_path"]).resolve()
        require(digest(location) == row["cache_sha256"], f"{location}: reference changed")
        coordinate_paths[row["asset_id"], row["cache_sha256"]] = location
        rows.append({**row, "cache_path": relpath(location, root)})

    structure_dir = native_structure or root / "structure"
    native_report = structure_dir / "structure_catalogue.json"
    structure_readiness_path = (
        native_report if native_report.is_file() else structure_dir / "structure_readiness.json"
    )
    readiness = read_json(structure_readiness_path)
    require(
        readiness["snapshot_manifest_sha256"] == manifest["snapshot_manifest_sha256"],
        "Structure readiness uses a different database snapshot",
    )
    if "views_manifest_sha256" in readiness:
        require(
            readiness["views_manifest_sha256"] == digest(manifest_path),
            "Native catalogue uses a different frozen view",
        )
    mapping_path = structure_dir / "reference_chain_mappings.csv"
    mapping_rows = read_csv(mapping_path)
    mapping = index(mapping_rows, "construct_id")
    require(len(mapping) == len(mapping_rows), "Duplicate preferred coordinate mappings")
    for construct_id, ref in mapping.items():
        chain_key = (construct_id, ref["assayed_chain_sha256"])
        require(
            chain_key in known_hashes,
            f"{construct_id}: structure chain is outside the eligible snapshot",
        )
        if formal_structure_cache:
            require(
                chain_key in single_chain_ids,
                f"{construct_id}: formal native geometry requires the mapped single chain",
            )
        require(
            ref["structure_assay_linkage"]
            in {
                "independent_crystal_reference",
                "same_study_crystal_reference",
                "independent_public_crystal_reference",
            },
            f"{construct_id}: structure may be downstream of outcome",
        )
        pdb = ref["pdb_id"]
        coord_path = verified_coordinates(
            pdb,
            ref["coordinates_sha256"],
            structure_dir,
            root / "structure",
            coordinate_paths,
        )
        require(
            0 <= float(ref["ca_coverage"]) <= float(ref["coord_coverage"]) <= 1,
            f"{pdb}: invalid coordinate coverage",
        )
        rows.append(
            feature_row(
                feature_kind="preferred_structure_mapping",
                construct_id=construct_id,
                sequence_id=ref["assayed_chain_sha256"],
                sequence_sha256=ref["assayed_chain_sha256"],
                chain_id=single_chain_ids[chain_key] if formal_structure_cache else "",
                asset_id=pdb,
                status="available_reference",
                source="experimental_exact",
                cache_path=relpath(coord_path, root),
                cache_sha256=ref["coordinates_sha256"],
                coverage_fraction=ref["coord_coverage"],
                model_feature_eligible="true",
                scope_json=canonical(ref),
            )
        )

    caches = structure_caches(structure_dir, mapping)
    combined = {}
    unavailable = {}
    if formal_structure_cache:
        combined, caches, evidence, unavailable = formal_features(
            formal_structure_cache,
            views,
            manifest,
            structure_readiness_path,
            mapping,
            caches,
            single_chain_ids.keys(),
        )
        for source, task, coordinates in evidence:
            use_as_feature = source["role"] == "geometry_available"
            rows.append(
                feature_row(
                    feature_kind="pilot_structure_evidence",
                    construct_id=source["construct_id"],
                    sequence_id=source["sequence_sha256"],
                    sequence_sha256=source["sequence_sha256"],
                    chain_id=single_chain_ids[source["construct_id"], source["sequence_sha256"]],
                    asset_id=task,
                    status="available_reference" if use_as_feature else "evidence_only",
                    source=source["source"],
                    cache_path=relpath(coordinates, root),
                    cache_sha256=source["coordinate_sha256"],
                    model_feature_eligible="false",
                    scope_json=canonical(source),
                )
            )

    _, qmeta, qindex, qmatrix = caches["quality"]
    ca_col = qmeta["feature_names"].index("ca_coverage")
    for name, (path, meta, row_index, _) in caches.items():
        for construct_id in sorted(eligible):
            coverage = mapping.get(construct_id)
            available = construct_id in row_index
            source, asset, sha = meta["provenance"], coverage["pdb_id"] if coverage else "", ""
            fraction = coverage["ca_coverage"] if coverage else 0.0
            reason = "" if available else "no_matching_pre_exposure_chain_geometry"
            scope = {"features": meta["feature_names"], "mapping": coverage}
            if formal_structure_cache:
                source = ""
                scope["source_record"] = None
                if available:
                    record, asset, qc = combined[construct_id]
                    source = "af2_public_seed_msa" if qc is not None else "experimental_exact"
                    sha = record.get("sequence_sha256", record.get("assayed_chain_sha256", ""))
                    fraction = float(qmatrix[qindex[construct_id], ca_col])
                    scope["source_record"] = record
                elif construct_id in unavailable:
                    reason = unavailable[construct_id]
            rows.append(
                feature_row(
                    feature_kind=f"structure_{name}",
                    construct_id=construct_id,
                    sequence_id=sha,
                    sequence_sha256=sha,
                    chain_id=single_chain_ids[construct_id, sha] if sha else "",
                    asset_id=asset,
                    status="available" if available else "missing",
                    source=source,
                    cache_path=relpath(path, root),
                    cache_sha256=meta["npz_sha256"],
                    model_feature_eligible=flag(available),
                    coverage_fraction=fraction,
                    cache_index=row_index.get(construct_id, ""),
                    missing_reason=reason,
                    scope_json=canonical(scope),
                )
            )

    ephod_eligible_path = root / "ephod" / "eligible_observations.csv"
    if ephod_eligible_path.is_file():
        observations_by_id = index(observations, "observation_id")
        ephod_eligible = read_csv(ephod_eligible_path)
        for record in ephod_eligible:
            original = observations_by_id[record["observation_id"]]
            require(
                record["construct_id"] == original["construct_id"]
                and (record["construct_id"], record["sequence_sha256"]) in known_hashes,
                "EpHod eligibility points to a different construct",
            )
        for construct_id, sha in sorted(
            {(r["construct_id"], r["sequence_sha256"]) for r in ephod_eligible}
        ):
            rows.append(
                feature_row(
                    feature_kind="ephod_construct_eligibility",
                    construct_id=construct_id,
                    sequence_id=sha,
                    sequence_sha256=sha,
                    asset_id="ephod",
                    status="eligible_for_extraction",
                    source="single_chain_enzyme_scope",
                    model_feature_eligible="false",
                    missing_reason="embeddings_not_verified_in_inventory",
                )
            )

    with TemporaryDirectory(dir=root) as temporary:
        stage = Path(temporary)
        name = "feature_inventory.csv"
        output = write_table(stage, name, FEATURE_FIELDS, rows)
        by_kind = Counter((row["feature_kind"], row["status"]) for row in rows)
        report = {
            "snapshot_manifest_sha256": manifest["snapshot_manifest_sha256"],
            "views_manifest_sha256": digest(manifest_path),
            "source_tables_sha256": {
                structure_readiness_path.name: digest(structure_readiness_path),
                "reference_chain_mappings.csv": digest(mapping_path),
                **(
                    {
                        name: digest(formal_structure_cache / name)
                        for name in (
                            "structure_feature_status.json",
                            "structure_feature_sources.csv",
                            "structure_replay.json",
                        )
                    }
                    if formal_structure_cache
                    else {}
                ),
                **(
                    {"eligible_observations.csv": digest(ephod_eligible_path)}
                    if ephod_eligible_path.is_file()
                    else {}
                ),
            },
            "inventory": output,
            "coverage": [
                {"feature_kind": kind, "status": status, "rows": total}
                for (kind, status), total in sorted(by_kind.items())
            ],
            "path_base": "Paths in feature_inventory.csv are relative to this directory.",
        }
        summary = stage / "feature_inventory.json"
        summary.write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        (stage / name).replace(root / name)
        summary.replace(root / summary.name)
    if formal_structure_cache:
        print(
            f"{len(rows)} feature rows. Model-usable structures: {len(combined)} "
            f"({len(mapping)} experimental, {len(combined) - len(mapping)} predicted)."
        )
    else:
        print(f"{len(rows)} feature rows. Model-usable structure references: {len(mapping)}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_root", type=Path)
    parser.add_argument("--embedding-metadata", type=Path, action="append", default=[])
    parser.add_argument("--native-structure", type=Path)
    parser.add_argument("--formal-structure-cache", type=Path)
    args = parser.parse_args()
    inventory(
        args.output_root,
        args.embedding_metadata,
        args.native_structure,
        args.formal_structure_cache,
    )
