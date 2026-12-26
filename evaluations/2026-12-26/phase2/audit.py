"""Read-only check for the local versioned protocol. No unlocking or image access."""

import hashlib
import json

from independence import OLD, D, read
from planning import P, build


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def audit():
    pins = json.loads((D / "lock.json").read_text())
    expected = {
        "README.md",
        "assessment.py",
        "audit.py",
        "decisions.csv",
        "identity.json",
        "independence.py",
        "planning.json",
        "planning.py",
        "protocol.json",
        "registration.csv",
        "test_phase2.py",
        "../phase1/holdout/register.csv",
        "../phase1/holdout/decisions.csv",
        "../phase1/holdout/checks.csv",
        "../phase1/author_check.csv",
        "../phase1/reader_summary.json",
        "../alkali_dynamic/draws.csv",
        "../alkali_dynamic/expected.csv",
        "../paired_evidence/sources.csv",
    }
    require(set(pins) == expected, "incomplete lock")
    for name, digest in pins.items():
        require(hashlib.sha256((D / name).read_bytes()).hexdigest() == digest, name)
    require(build() == json.loads((D / "planning.json").read_text()), "planning snapshot")
    evidence = json.loads((D / "identity.json").read_text())
    origin = {
        r["group"]: r["pmcid"]
        for r in read(OLD / "holdout/register.csv")
        if r["status"] == "candidate"
    }
    decisions = read(D / "decisions.csv")
    require(
        len(decisions) == 2 and origin == {a["group"]: a["pmcid"] for a in decisions},
        "candidate coverage",
    )
    require(P["candidate_decisions"] == {a["group"]: a["disposition"] for a in decisions}, "status")
    require(
        all(a["release"] == "no" and a["confirmatory_groups"] == "0" for a in decisions),
        "reservation",
    )
    for code, pmcid in origin.items():
        require(evidence[code]["pmcid"] == pmcid, code)
    require(
        any(r[2] and r[0] == "PMC12648627" for r in evidence["B04"]["local_name_or_id_matches"]),
        "team",
    )
    require(
        evidence["B05"]["glcdh_citations"] == ["ref5"]
        and evidence["B05"]["ec"] == evidence["P40288"]["EC number"],
        "family",
    )
    inputs = P["required_before_release"]
    missing = [k for k, v in inputs.items() if v is None]
    require(
        inputs["confirmed_nonpublic_blocks"] == 0
        and missing
        and P["public_papers_confirmation_eligible"] is False,
        "release invalid",
    )
    return {
        "protocol": P["version"],
        "release": False,
        "unverified": missing,
        "eligible": 0,
        "pins": len(pins),
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
