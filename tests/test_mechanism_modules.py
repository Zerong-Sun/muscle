"""The four alkali mechanism modules and the coordinated chemical prior."""

import csv
import json
import math
from importlib import import_module
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
MODEL_DIR = SCRIPTS / "validation" / "mechanisms"
CIP = {"ph": 13.7, "temperature_c": 25}


@pytest.fixture
def mechanisms(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("mechanisms")


@pytest.fixture
def common(mechanisms):
    return import_module("mechanisms.common")


def module(name):
    return import_module(f"mechanisms.{name}")


def applied(result, rule=None):
    return [
        entry
        for entry in result.sites
        if entry["applied"] and (rule is None or entry["rule"] == rule)
    ]


@pytest.mark.parametrize("path", sorted(MODEL_DIR.glob("*.json")), ids=lambda path: path.stem)
def test_rule_files_match_their_digests_and_cite_catalog_papers(common, path):
    document = json.loads(path.read_text(encoding="utf-8"))
    assert common.payload_digest(document["payload"]) == document["payload_sha256"]
    if path.stem != "ordinal_bands":
        common.load_model(path.stem)


def test_tampered_rule_file_is_rejected(common, tmp_path, monkeypatch):
    document = json.loads((MODEL_DIR / "m2_cleavage.json").read_text(encoding="utf-8"))
    document["payload"]["rules"][0]["band"] = "high"
    (tmp_path / "m2_cleavage.json").write_text(json.dumps(document), encoding="utf-8")
    monkeypatch.setattr(common, "MODEL_DIR", tmp_path)
    common._verified_model.cache_clear()
    try:
        with pytest.raises(ValueError, match="digest"):
            common.load_model("m2_cleavage")
    finally:
        common._verified_model.cache_clear()


def test_results_cannot_alter_the_cached_rule_files(common):
    m2 = module("m2_cleavage")
    result = m2.score_sequence("AS", exposure={})
    result.not_scored[0]["reason"] = "changed by a caller"
    assert common.load_model("m2_cleavage")["not_scored"][0]["reason"] != "changed by a caller"


def test_unstated_ph_does_not_fire_acid_and_alkaline_rules_together(mechanisms, common):
    report = mechanisms.score_construct("ADPASGGSADNGK", exposure={})
    fired = {
        code: {entry["rule"] for entry in report["modules"][code]["sites"] if entry["applied"]}
        for code in mechanisms.MODULES
    }
    assert fired["M2"] == set()
    assert fired["M3"] == {"succinimide_racemization"}
    m1_regimes = {entry["regime"] for entry in report["modules"]["M1"]["sites"]}
    assert m1_regimes == {common.UNSPECIFIED}
    m2_regimes = {entry["regime"] for entry in report["modules"]["M2"]["sites"]}
    assert m2_regimes == {common.REQUIRES_EXPOSURE}
    ammonia = module("m2_cleavage").score_sequence("ANPA", exposure={"alkali": "ammonia"})
    assert applied(ammonia, "asn_pro_ammonia")[0]["regime"] == common.UNSPECIFIED


def test_bands_are_an_order_between_the_floor_and_the_open_end(common):
    bands = common.bands()
    assert common.BASELINE_SCORE < bands["context"] < bands["elevated"] < bands["high"] < 10


def test_unknown_exposure_fields_and_non_canonical_sequences_are_refused(mechanisms):
    with pytest.raises(ValueError, match="Unknown exposure"):
        mechanisms.score_construct("ANGA", exposure={"naoh_m": 0.5})
    with pytest.raises(ValueError, match="canonical"):
        mechanisms.score_construct("ANXA")


def test_m1_is_the_existing_lability_score(mechanisms):
    score = import_module("alkali_lability_score")
    sequence = "VDNKFNKEQQNAFYEILHLPNLNEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK"
    result = module("m1_deamidation").score_sequence(sequence, exposure={})
    expected = score.protein_lability(score.score_chain(sequence))["protein_score"]
    assert result.protein_score == pytest.approx(expected)


def test_m1_matches_the_structure_protected_literature_score(mechanisms):
    pytest.importorskip("Bio")
    literature = import_module("alkali_lability_literature")
    chain = literature.read_chain(literature.Z_STRUCTURE)
    report = mechanisms.score_construct(literature.Z_DOMAIN, chain=chain)
    expected = literature.protected_score(literature.Z_DOMAIN)["protein_score"]
    assert report["modules"]["M1"]["protein_score"] == pytest.approx(expected)
    assert report["structure"] == "coordinates"
    assert report["disulfides"] == []


def test_m1_floors_acid_exposure_and_extrapolates_above_ph_12(mechanisms):
    m1 = module("m1_deamidation")
    acid = m1.score_sequence("GNGG", exposure={"ph": 3})
    assert acid.unit_scores[1] == pytest.approx(m1.BASELINE_SCORE)
    assert acid.status == "no_rule_applies_under_this_exposure"
    within = m1.score_sequence("GNGG", exposure={"ph": 7.4})
    cip = m1.score_sequence("GNGG", exposure=CIP)
    assert cip.sites[0]["regime"] == "extrapolated_above_measured_ph"
    assert cip.unit_scores[1] == pytest.approx(within.unit_scores[1])


def test_m1_sequence_order_against_sydow_is_recorded_not_fitted(mechanisms):
    m1 = module("m1_deamidation")
    literature = import_module("alkali_lability_literature")
    path = SCRIPTS / "mechanism_library" / "data" / "sydow2014_sites.csv"
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    rho = {}
    for residue in "ND":
        scores, observed = [], []
        for row in rows:
            if row["residue"] != residue or len(row["motif"]) != 2 or not row["modified_percent"]:
                continue
            result = m1.score_sequence(f"G{row['motif']}G", exposure={"ph": float(row["pH"])})
            scores.append(result.unit_scores[1])
            observed.append(
                float(row["modified_percent"]) - float(row["modified_percent_unstressed"] or 0)
            )
        rho[residue] = (len(scores), round(literature._spearman(scores, observed), 2))
    assert rho == {"N": (17, -0.31), "D": (15, 0.39)}


def test_m2_scores_peptide_bonds_and_keeps_exposure_gates(mechanisms):
    m2 = module("m2_cleavage")
    result = m2.score_sequence("ANSANPAGGA", exposure={"ph": 10})
    assert result.unit == "peptide_bond"
    assert len(result.unit_scores) == 9
    assert {entry["rule"] for entry in applied(result)} >= {"asn_ser", "gly_gly_or_gly_ser"}
    assert not applied(result, "asn_pro_ammonia")
    assert applied(
        m2.score_sequence("ANPA", exposure={"ph": 10, "alkali": "NH4OH"}), "asn_pro_ammonia"
    )
    assert not applied(m2.score_sequence("ANPA", exposure={}), "asn_pro_ammonia")
    acid = m2.score_sequence("ANSA", exposure={"ph": 5})
    assert not applied(acid, "asn_ser")
    single = m2.score_sequence("A", exposure={})
    assert single.protein_score is None and single.unit_scores == []


def test_m2_acidic_asp_pro_does_not_score_under_alkali(mechanisms):
    m2 = module("m2_cleavage")
    assert applied(m2.score_sequence("ADPA", exposure={"ph": 4.5}), "asp_pro")
    alkaline = m2.score_sequence("ADPA", exposure={"ph": 10})
    assert not applied(alkaline, "asp_pro")
    assert any(entry["rule"] == "asp_pro" for entry in alkaline.sites)


def test_m3_thiol_state_is_not_guessed(mechanisms, common):
    m3 = module("m3_elimination")
    unknown = m3.score_sequence("ACAACA", exposure=CIP)
    assert {entry["rule"] for entry in applied(unknown)} >= {"cysteine_thiol_state_unknown"}
    assert not applied(unknown, "cystine_alkali")
    bonded = m3.score_sequence("ACAACA", exposure=CIP, disulfides=[(2, 5)])
    assert len(applied(bonded, "cystine_alkali")) == 2
    assert bonded.unit_scores[1] == pytest.approx(common.band_score("elevated"))
    with pytest.raises(ValueError, match="not Cys"):
        m3.score_sequence("ACAACA", exposure=CIP, disulfides=[(1, 2)])


def test_m3_volkin_rates_apply_only_at_their_measured_points(mechanisms, common):
    m3 = module("m3_elimination")
    score = import_module("alkali_lability_score")
    hot = m3.score_sequence("ACAACA", exposure={"ph": 8, "temperature_c": 100}, disulfides=[(2, 5)])
    (rate, _) = applied(hot, "cystine_volkin_rate")
    expected = score.lability_score(math.log(2) / 0.8 / 24)
    assert rate["score"] == pytest.approx(expected)
    assert hot.unit_scores[1] == pytest.approx(expected)
    between = m3.score_sequence(
        "ACAACA", exposure={"ph": 7, "temperature_c": 100}, disulfides=[(2, 5)]
    )
    assert not applied(between, "cystine_volkin_rate")
    bound = applied(between, "cystine_volkin_between")
    assert [entry["start"] for entry in bound] == [2, 5]
    assert bound[0]["score"] == pytest.approx(score.lability_score(math.log(2) / 0.06 / 24))
    below = m3.score_sequence(
        "ACAACA", exposure={"ph": 5, "temperature_c": 100}, disulfides=[(2, 5)]
    )
    assert applied(below, "cystine_volkin_range")[0]["score"] == common.band_score("high")
    unstated = m3.score_sequence("ACAACA", exposure={}, disulfides=[(2, 5)])
    assert not applied(unstated)


def test_m3_cystine_score_does_not_dip_between_the_volkin_points(mechanisms):
    m3 = module("m3_elimination")
    scores = [
        m3.score_sequence(
            "ACAACA", exposure={"ph": ph, "temperature_c": 100}, disulfides=[(2, 5)]
        ).unit_scores[1]
        for ph in (5, 6, 6.5, 7, 7.5, 8)
    ]
    assert scores == sorted(scores)


def _cysteine_model(chains):
    """A minimal Biopython model: one Cys per chain with its SG at the given point."""
    pytest.importorskip("Bio")
    from Bio.PDB.Atom import Atom
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Residue import Residue

    model = Model(0)
    for chain_id, residues in chains.items():
        chain = Chain(chain_id)
        for residue_id, coord in residues:
            residue = Residue(residue_id, "CYS", "")
            residue.add(Atom("SG", coord, 0.0, 1.0, " ", " SG ", 1, "S"))
            chain.add(residue)
        model.add(chain)
    return model


def test_coordinates_find_intra_and_interchain_disulfides(mechanisms):
    coordinator = import_module("mechanisms.coordinator")
    model = _cysteine_model(
        {
            "A": [((" ", 2, " "), (0.0, 0.0, 0.0)), ((" ", 4, " "), (2.0, 0.0, 0.0))],
            "B": [((" ", 1, " "), (10.0, 0.0, 0.0)), ((" ", 3, " "), (30.0, 0.0, 0.0))],
            "C": [((" ", 1, " "), (10.0, 2.0, 0.0)), ((" ", 5, "A"), (0.0, 2.0, 0.0))],
        }
    )
    assert coordinator.disulfide_pairs(model["A"], "ACACA") == [(2, 4)]
    assert coordinator.interchain_disulfides(model["A"], "ACACA") == [2]
    assert coordinator.interchain_disulfides(model["B"], "CAC") == [1]
    assert coordinator.disulfide_pairs(model["B"], "CAC") == []
    with pytest.raises(ValueError, match="insertion code"):
        coordinator.disulfide_pairs(model["C"], "CAAAC")
    report = mechanisms.score_construct("CAC", exposure=CIP, chain=model["B"])
    assert report["interchain_disulfides"] == [1]
    free = [entry for entry in report["modules"]["M3"]["sites"] if entry["start"] == 3]
    assert {entry["thiol_state"] for entry in free} == {"free"}
    (cystine,) = [
        entry
        for entry in report["modules"]["M3"]["sites"]
        if entry["applied"] and entry["rule"] == "cystine_alkali"
    ]
    assert cystine["start"] == 1 and cystine["interchain_disulfide"]


def test_m3_modifications_and_racemization(mechanisms, common):
    m3 = module("m3_elimination")
    result = m3.score_sequence("ASTDSANG", exposure=CIP, modifications={2: "phospho"})
    assert applied(result, "modified_ser_thr")[0]["start"] == 2
    assert applied(result, "asp_promoted_racemization")[0]["start"] == 4
    assert applied(result, "succinimide_racemization")
    assert {row["kind"] for row in result.intermediates} >= {"dehydroalanine"}
    with pytest.raises(ValueError, match="Ser or Thr"):
        m3.score_sequence("ASTD", exposure=CIP, modifications={1: "phospho"})


def test_m4_crosslinks_need_an_m3_intermediate_and_do_not_reuse_m3_scores(mechanisms, common):
    m4 = module("m4_crosslink_oxidation")
    alone = m4.score_sequence("AKAAA", exposure=CIP)
    assert not applied(alone)
    assert alone.sites[0]["regime"] == "depends_on_m3_intermediate"
    report = mechanisms.score_construct("ASAKA", exposure=CIP)
    m4_sites = report["modules"]["M4"]["sites"]
    (lysinoalanine,) = [entry for entry in m4_sites if entry["rule"] == "lysinoalanine"]
    assert lysinoalanine["applied"]
    assert report["modules"]["M3"]["intermediates"]
    m4 = report["modules"]["M4"]
    assert m4["unit_scores"][3] == pytest.approx(lysinoalanine["score"])
    assert m4["unit_scores"][1] == pytest.approx(common.BASELINE_SCORE)


def test_m4_oxidation_needs_a_declared_oxidant(mechanisms):
    m4 = module("m4_crosslink_oxidation")
    assert not applied(m4.score_sequence("AMA", exposure={}), "oxidation_susceptible")
    assert not applied(
        m4.score_sequence("AMA", exposure={"oxidant_present": False}), "oxidation_susceptible"
    )
    assert applied(
        m4.score_sequence("AMA", exposure={"oxidant_present": True}), "oxidation_susceptible"
    )


def test_coordinator_reports_four_scores_and_a_max_prior_without_summing(mechanisms):
    report = mechanisms.score_construct("ACNGNSNPQDGKSTMCDPGG", exposure=CIP, disulfides=[(2, 16)])
    scores = {code: report["modules"][code]["protein_score"] for code in mechanisms.MODULES}
    prior = report["chemical_prior"]
    assert prior["score"] == max(scores.values())
    assert prior["module"] == max(scores, key=scores.get)
    assert prior["status"] == "ranking_prior_not_calibrated"
    assert prior["rates_summed"] is False
    assert all(0 < value < 10 for value in scores.values())
    bonds = report["modules"]["M2"]["unit_scores"]
    for index, row in enumerate(report["residue_prior"]):
        candidates = [report["modules"][code]["unit_scores"][index] for code in ("M1", "M3", "M4")]
        candidates += bonds[max(0, index - 1) : index + 1]
        assert row["score"] == pytest.approx(max(candidates))
    assert len(report["residue_prior"]) == 20


def test_summary_keeps_applied_sites_only(mechanisms):
    report = mechanisms.score_construct("ANGADPA", exposure={"ph": 10})
    summary = mechanisms.summarize(report, top=2)
    assert set(summary["modules"]) == set(mechanisms.MODULES)
    for entry in summary["modules"].values():
        assert len(entry["top_sites"]) <= 2
        assert all(site["score"] is not None for site in entry["top_sites"])


def test_physchem_reports_modules_and_tags_existing_rows(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    risk = import_module("alkali_risk_score")
    case = {
        "case_id": "modules",
        "sequence": "ACNGNSNPQDG",
        "physchem": {},
        "conditions": {"ph": 10, "temperature_c": 25, "duration_h": 1},
    }
    report = risk.build_risk_report(case)
    calculation = report["physchem"]
    summary = calculation["mechanisms"]["A"]
    assert set(summary["modules"]) == {"M1", "M2", "M3", "M4"}
    assert summary["exposure"]["ph"] == 10
    modules = {row["mechanism"]: row["mechanism_module"] for row in calculation["chemical_sites"]}
    assert modules["asn_deamidation"] == "M1"
    assert modules["cysteine_redox_context"] == "M3"
    assert {row["mechanism_module"] for row in calculation["backbone_candidates"]} == {"M2"}
    rows = [
        row
        for row in import_module("alkali_physchem").physchem_table_rows(calculation)
        if row["section"] == "physchem_mechanism_module"
    ]
    assert {row["mechanism_or_axis"] for row in rows} == {
        "mechanism.M1",
        "mechanism.M2",
        "mechanism.M3",
        "mechanism.M4",
        "mechanism.chemical_prior",
    }
    assert set().union(*rows) <= set(risk.TABLE_FIELDS)
    assert report["indices"]["total"]["negative_score"] is None


def test_physchem_asn_ser_rows_come_from_module_m2(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    risk = import_module("alkali_risk_score")
    m2 = import_module("mechanisms.m2_cleavage")
    common = import_module("mechanisms.common")
    sequence = "ANSGGNSKNSA"
    for ph in (None, 5, 7, 13.7):
        conditions = {} if ph is None else {"ph": ph}
        case = {"case_id": "ns", "sequence": sequence, "physchem": {}, "conditions": conditions}
        rows = risk.build_risk_report(case)["physchem"]["backbone_candidates"]
        expected = [
            (entry["start"], entry["end"])
            for entry in m2.rule_sites(sequence, exposure=conditions, rule_ids={"asn_ser"})
            if entry["regime"] == common.WITHIN
        ]
        assert [(row["start"], row["end"]) for row in rows] == expected
        assert len(expected) == (3 if ph is not None and ph >= 7 else 0)


def test_physchem_keeps_unknown_residues_and_impossible_ph_out_of_the_modules(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    risk = import_module("alkali_risk_score")
    unknown = {"case_id": "x", "sequence": "ANSXNSA", "physchem": {}, "conditions": {"ph": 10}}
    calculation = risk.build_risk_report(unknown)["physchem"]
    assert calculation["mechanisms"]["A"] == {"status": "non_canonical_sequence"}
    assert [row["start"] for row in calculation["backbone_candidates"]] == [2, 5]
    impossible = {**unknown, "sequence": "ANSA", "conditions": {"ph": 15}}
    calculation = risk.build_risk_report(impossible)["physchem"]
    assert calculation["mechanisms"]["A"] == {"status": "exposure_outside_module_range"}
    assert calculation["backbone_candidates"] == []
    physchem = import_module("alkali_physchem")
    assert not [
        row
        for row in physchem.physchem_table_rows(calculation)
        if row["section"] == "physchem_mechanism_module"
    ]
