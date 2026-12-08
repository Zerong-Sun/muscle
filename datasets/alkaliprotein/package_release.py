"""Package independently verified, redistribution-reviewed tables for the two hosts."""

import argparse
import csv
import json
import re
from hashlib import file_digest, sha256
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from verify_dataset import verify

HERE = Path(__file__).resolve().parent
TABLE_FILENAME = "{table}.csv"


def audit_bundle(snapshot, directory):
    manifest_hash = sha256((snapshot / "manifest.json").read_bytes()).hexdigest()
    combined = {
        name: (directory / name).read_bytes()
        for name in (
            "condition_coverage.json",
            "study_family_coverage.csv",
            "homology_edges.csv",
            "homology_audit.json",
            "archived_prediction_coverage.json",
        )
    }
    for name in combined:
        if (
            name.endswith(".json")
            and json.loads(combined[name])["snapshot_manifest_sha256"] != manifest_hash
        ):
            raise ValueError(f"{name} refers to a different snapshot")
    homology = json.loads(combined["homology_audit.json"])
    if homology["homology_edges_sha256"] != sha256(combined["homology_edges.csv"]).hexdigest():
        raise ValueError("Homology edges do not match their audit")
    for name, expected in homology.get("table_sha256", {}).items():
        if name not in {
            "homology_edges.csv",
            "homology_fold_assignments.csv",
            "homology_exclusion_groups.csv",
            "pfam_hits.csv",
            "pfam_domain_links.csv",
        }:
            raise ValueError(f"Unexpected homology table {name}")
        combined[name] = (directory / name).read_bytes()
        if sha256(combined[name]).hexdigest() != expected:
            raise ValueError(f"{name} does not match its audit")
    if json.loads((snapshot / "manifest.json").read_bytes()).get("source_reconciliation_update"):
        name = "proprime_source_reconciliation.md"
        combined[name] = (HERE / name).read_bytes()
    combined["SHA256SUMS"] = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(combined.items())
    ).encode()
    buffer = BytesIO()
    with ZipFile(buffer, "w") as archive:
        for name, data in sorted(combined.items()):
            archive.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED, compresslevel=9)
    return buffer.getvalue()


def report_bundle(snapshot, rows, directory):
    snapshot_hash = sha256((snapshot / "manifest.json").read_bytes()).hexdigest()
    files = {}
    views = directory / "views"
    report = json.loads((views / "report_views_manifest.json").read_text())
    if report["snapshot_manifest_sha256"] != snapshot_hash:
        raise ValueError("Report views refer to a different snapshot")
    for name in (
        "direct_retention.csv",
        "chemical_site.csv",
        "auxiliary_assay.csv",
        "host_environment.csv",
        "unlabeled_sequence.csv",
        "source_coverage.csv",
    ):
        data = (views / name).read_bytes()
        if sha256(data).hexdigest() != report["views"][name]["sha256"]:
            raise ValueError(f"Invalid report view {name}")
        files[f"views/{name}"] = data
    files["views/report_views_manifest.json"] = (views / "report_views_manifest.json").read_bytes()
    baseline = (directory / "retrospective_scores.json").read_bytes()
    if json.loads(baseline)["snapshot_manifest_sha256"] != snapshot_hash:
        raise ValueError("Report baseline refers to a different snapshot")
    files["retrospective_scores.json"] = baseline

    structures = directory / "structures"
    structure_manifest = json.loads((structures / "bundle_manifest.json").read_text())
    snapshot_inputs = structure_manifest["source_snapshot"]["files"]
    if set(snapshot_inputs) != {"manifest.json", "observations.csv", "chains.csv"}:
        raise ValueError("Structure snapshot inputs do not match the expected tables")
    for name, item in snapshot_inputs.items():
        data = (snapshot / name).read_bytes()
        if sha256(data).hexdigest() != item["sha256"] or len(data) != item["size_bytes"]:
            raise ValueError("Structure bundle refers to a different dataset")
    chain_index = {row["chain_id"]: row for row in rows["chains"]}
    observation_index = {row["observation_id"]: row for row in rows["observations"]}
    pdb_ids = set()
    with (structures / "structures.csv").open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            path = row["mmcif_path"]
            if not re.fullmatch(r"mmcif/[0-9][A-Za-z0-9]{3}\.cif", path):
                raise ValueError(f"Invalid coordinate filename {path}")
            data = (structures / path).read_bytes()
            if sha256(data).hexdigest() != row["sha256"] or len(data) != int(row["size_bytes"]):
                raise ValueError(f"Invalid coordinate hash or size for {path}")
            pdb_ids.add(row["pdb_id"])
            files[f"structures/{path}"] = data
    with (structures / "structure_chain_mapping.csv").open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            chain = chain_index[row["assayed_chain_id"]]
            observation = observation_index[row["observation_id"]]
            if (
                chain["sequence_sha256"] != row["assayed_chain_sha256"]
                or chain["construct_id"] != row["construct_id"]
                or observation["construct_id"] != row["construct_id"]
                or row["pdb_id"] not in pdb_ids
            ):
                raise ValueError(f"Unbound structure mapping {row['observation_id']}")
    for name in (
        "structures.csv",
        "structure_chain_mapping.csv",
        "README.md",
        "bundle_manifest.json",
    ):
        files[f"structures/{name}"] = (structures / name).read_bytes()
    for name, item in structure_manifest["files"].items():
        data = files[f"structures/{name}"]
        if sha256(data).hexdigest() != item["sha256"] or len(data) != item["size_bytes"]:
            raise ValueError(f"Structure artifact changed: {name}")
    followup = directory / "followup"
    if followup.is_dir():
        for name in (
            "retrospective_auxiliary_scores.json",
            "public_readiness_summary.json",
            "feature_manifest.json",
        ):
            data = (followup / name).read_bytes()
            if json.loads(data)["snapshot_manifest_sha256"] != snapshot_hash:
                raise ValueError(f"Follow-up audit {name} refers to a different snapshot")
            files[f"followup/{name}"] = data
        features = json.loads(files["followup/feature_manifest.json"])
        if (
            features["structure_bundle_manifest_sha256"]
            != sha256(files["structures/bundle_manifest.json"]).hexdigest()
        ):
            raise ValueError("Structure features and structure bundle differ")
        transfer_path = followup / "retrospective_transfer_coverage.json"
        if transfer_path.is_file():
            data = transfer_path.read_bytes()
            transfer = json.loads(data)
            if (
                transfer["snapshot_manifest_sha256"] != snapshot_hash
                or transfer["fold_assignment_sha256"]
                != features["homology_fold_assignments_sha256"]
            ):
                raise ValueError("Transfer audit refers to a different snapshot or fold assignment")
            files[f"followup/{transfer_path.name}"] = data
        for name in ("residue_features.csv", "ablation_eligibility.json"):
            data = (followup / name).read_bytes()
            item = features["files"][name]
            if sha256(data).hexdigest() != item["sha256"] or len(data) != item["size_bytes"]:
                raise ValueError(f"Invalid structure feature artifact {name}")
            files[f"followup/{name}"] = data
    files["SHA256SUMS"] = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(files.items())
    ).encode()
    buffer = BytesIO()
    with ZipFile(buffer, "w") as archive:
        for name, data in sorted(files.items()):
            archive.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED, compresslevel=9)
    return buffer.getvalue()


def package(snapshot, destination, version, audit_dir=None, report_dir=None):
    if not re.fullmatch(r"\d+\.\d+\.\d+", version):
        raise ValueError("Version must have major, minor, and patch numbers")
    manifest_path = snapshot / "manifest.json"
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    if manifest["scope"] != "redistribution_reviewed":
        raise ValueError("Release packaging requires a redistribution-reviewed snapshot.")
    rows = verify(snapshot)
    if manifest_path.read_bytes() != manifest_bytes:
        raise ValueError("Snapshot manifest changed while being verified.")
    if not rows["observations"] or any(
        row["redistribution"] != "reviewed" for row in rows["observations"]
    ):
        raise ValueError(
            "Release requires at least one reviewed observation and every row reviewed."
        )
    destination.mkdir(parents=True, exist_ok=True)
    payload = {}
    config_lines = [
        "---",
        "language:",
        *(["- en"] if version == "0.6.2" else []),
        "- zh",
        "tags:",
        "- proteins",
        "- alkali-stability",
        "license: other",
        "configs:",
    ]
    for table in rows:
        relative = TABLE_FILENAME.format(table=table)
        contents = (snapshot / relative).read_bytes()
        if sha256(contents).hexdigest() != manifest["tables"][table]["sha256"]:
            raise ValueError(f"Verified table changed during packaging: {relative}")
        payload[relative] = contents
        if rows[table]:
            config_lines.extend(
                [
                    f"- config_name: {table}",
                    "  data_files:",
                    "  - split: development",
                    f"    path: {relative}",
                ]
            )
            if table == "observations":
                config_lines.append("  default: true")
    config_lines.extend(["---", ""])
    body = (HERE / "README.md").read_text(encoding="utf-8")
    body = body.split("## 本地重建", 1)[0]
    if version == "0.6.2":
        body = (HERE / "README.en.md").read_text(encoding="utf-8") + "\n" + body
    candidates = sum(
        row["candidate_status"] == "direct_full_sequence_candidate" for row in rows["observations"]
    )
    body += (
        f"v{version} 分发快照共 {len(rows['observations']):,} 条观测，"
        f"其中 {candidates:,} 条直接读数关联完整受测链候选。"
        "支持的任务和严格候选范围见数据表，全部已知历史标签都属于 development。"
        "空表可下载核查，Hub 数据查看器只注册非空表。\n"
    )
    if audit_dir:
        payload["audit_bundle.zip"] = audit_bundle(snapshot, audit_dir)
        body += (
            "\n[快照审计包](audit_bundle.zip)记录实际工况覆盖、研究与家族混杂、"
            "30%／40%／50% 的全链相似度敏感性，以及历史折外预测与当前观测的对应关系。"
            "相似度结果采用双向至少 80% 链覆盖，历史折外预测沿用各自原折。"
            "母样、面板和盲测的证据状态分别记录。新版审计若含 homology_fold_assignments.csv，"
            "该表给出各阈值实际开发折；homology_exclusion_groups.csv 给出辅助监督也需排除的组。\n"
        )
    if report_dir:
        payload["data_expansion_report_assets.zip"] = report_bundle(snapshot, rows, report_dir)
        body += (
            "\n[扩展报告配套包](data_expansion_report_assets.zip)包含五个证据视图、"
            "实验结构坐标和逐链映射，以及冻结序列表征的回顾性跨研究基线。"
            "宿主环境视图是来源索引，未发布菌株级数据；"
            "无耐碱标签的序列索引仍保留已知的辅助任务关联。\n"
        )
        if (report_dir / "followup").is_dir():
            body += (
                "\n配套包的 followup 子目录还提供最适 pH 辅助对照、逐残基坐标特征与"
                "结构消融准入结果、宿主候选及桥接覆盖汇总。测试研究关联的辅助数据先行排除。\n"
            )
    payload["README.md"] = ("\n".join(config_lines) + body).encode()
    payload["manifest.json"] = manifest_bytes
    payload["verify_dataset.py"] = (HERE / "verify_dataset.py").read_bytes()
    files = destination / "hf-files"
    if files.exists():
        managed = set(payload) | {"audit_bundle.zip", "data_expansion_report_assets.zip"}
        if (
            files.is_symlink()
            or not files.is_dir()
            or any(
                child.name not in managed or not child.is_file() or child.is_symlink()
                for child in files.iterdir()
            )
        ):
            raise ValueError("Existing hf-files directory contains unmanaged files.")
    with TemporaryDirectory(dir=destination, prefix=".release-") as temp:
        stage = Path(temp)
        archive_path = stage / f"alkaliprotein-v{version}.zip"
        with ZipFile(archive_path, "w") as archive:
            for name, contents in sorted(payload.items()):
                archive.writestr(
                    ZipInfo(name), contents, compress_type=ZIP_DEFLATED, compresslevel=9
                )
        with ZipFile(archive_path) as archive:
            if invalid := archive.testzip():
                raise ValueError(f"Invalid archive member {invalid}")
        with archive_path.open("rb") as handle:
            checksum = file_digest(handle, "sha256").hexdigest()
        (stage / "SHA256SUMS").write_text(f"{checksum}  {archive_path.name}\n", encoding="utf-8")
        replacement = stage / "hf-files"
        replacement.mkdir()
        for name, contents in payload.items():
            (replacement / name).write_bytes(contents)
        previous = stage / "previous-hf-files"
        if files.exists():
            files.replace(previous)
        try:
            replacement.replace(files)
        except OSError:
            if previous.exists():
                previous.replace(files)
            raise
        archive_path.replace(destination / archive_path.name)
        (stage / "SHA256SUMS").replace(destination / "SHA256SUMS")
    print(f"{checksum}  {destination / archive_path.name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--version", default="0.1.0")
    parser.add_argument("--audit-dir", type=Path)
    parser.add_argument("--report-dir", type=Path)
    args = parser.parse_args()
    package(args.snapshot, args.destination, args.version, args.audit_dir, args.report_dir)
