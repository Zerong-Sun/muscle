import csv
import json
import sys
from pathlib import Path

import pytest

from datasets.alkaliprotein.mpnn_bias import export_bias as bias
from datasets.alkaliprotein.mpnn_bias import sample


def parsed(name, **chains):
    x = dict(name=name, seq="".join(chains.values()), num_of_chains=len(chains))
    for c, s in chains.items():
        x["seq_chain_" + c] = s
        x["coords_chain_" + c] = {
            a + "_chain_" + c: [[0, 1, 2] for _ in s] for a in ("N", "CA", "C", "O")
        }
    return x


def cli(tmp_path, monkeypatch, records, **kwargs):
    src = tmp_path / "parsed.jsonl"
    src.write_text("".join(json.dumps(x) + "\n" for x in records))
    folder = tmp_path / "result"
    args = [
        "export_bias",
        str(src),
        str(folder),
        "--ph",
        "10",
        "--hours",
        "1",
        "--celsius",
        "37",
        "--sampling-temp",
        "0.1",
        "--model",
        "m2",
    ]
    for k, v in kwargs.items():
        if isinstance(v, dict):
            file = tmp_path / (k + ".json")
            file.write_text(json.dumps(v))
            v = file
        args.extend(["--" + k, str(v)])
    monkeypatch.setattr(sys, "argv", args)
    bias.main()
    return folder


def test_multi_structure_fixed_and_round(tmp_path, monkeypatch):
    result = cli(
        tmp_path,
        monkeypatch,
        [parsed("one", B="TAC", A="GG"), parsed("two", A="HNS")],
        current={"one": {"B": "NAC"}},
        fixed={"one": {"B": [1]}},
        positions={"one": {"B": [1, 2]}, "two": {"A": [3]}},
    )
    data = (result / "bias_by_res.jsonl").read_text()
    assert len(data.splitlines()) == 1
    obj = json.loads(data)
    assert set(obj) == {"one", "two"}
    assert len(obj["one"]["B"]) == 3
    assert all(len(r) == 21 for r in obj["one"]["B"])
    assert obj["one"]["B"][1][0] == obj["one"]["B"][1][-1] == 0
    assert max(obj["one"]["B"][1]) == pytest.approx(0.05)
    assert json.loads((result / "fixed_positions.jsonl").read_text())["one"] == {
        "B": [1, 3],
        "A": [1, 2],
    }
    assert json.loads((result / "parsed.jsonl").read_text().splitlines()[0])["seq"] == "NACGG"
    assert not any(obj["one"]["B"][0])
    with (result / "contrasts.csv").open() as f:
        assert len(list(csv.DictReader(f))) == 38
    (result / "bias_by_res.jsonl").write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        sample.sample(result, tmp_path, tmp_path / "run", 1, 41)


@pytest.mark.parametrize(
    "opts",
    [
        {"positions": {"bad": {"A": [1]}}},
        {"fixed": {"one": {"B": [1]}}},
        {"positions": {"one": {"A": [0]}}},
        {"positions": {"one": {"A": [4]}}},
        {"current": {"one": {"A": "AY"}}},
        {"current": {"one": {"A": "A-X"}}},
        {"celsius": 90},
        {"strength": "nan"},
        {"fixed": {"one": {"A": [1, 2, 3]}}},
    ],
)
def test_bad_input_is_atomic(tmp_path, monkeypatch, opts):
    with pytest.raises(SystemExit):
        cli(tmp_path, monkeypatch, [parsed("one", A="AYG")], **opts)
    assert not (tmp_path / "result").exists()


def test_mask_missing_backbone(tmp_path, monkeypatch):
    x = parsed("one", A="G-G")
    x["coords_chain_A"]["N_chain_A"][2][0] = float("nan")
    result = cli(tmp_path, monkeypatch, [x], current={"one": {"A": "GGG"}})
    assert json.loads((result / "fixed_positions.jsonl").read_text())["one"]["A"] == [2, 3]


def test_temperature_and_sign():
    def fake(seqs):
        return [-s.count("C") for s in seqs]

    for t in (25, 60):
        w = bias.weight("temperature", t)
        rows, _ = bias.matrix("AT", [0], w, 0.05, fake, 5)
        assert rows[0][1] == pytest.approx(0.05 * (1 - 2 * w))
        assert rows[0][0] == rows[0][-1] == 0
        assert (rows[0][1] > 0) == (t == 25)
    zero, _ = bias.matrix("AT", [0], 0.0, 0.0, None, 4)
    assert not any(zero[0])
    assert bias.m2_delta("AG", 0, "N") != bias.m2_delta("AA", 0, "N")


def test_unwrap_proteinmpnn(tmp_path):
    folder = tmp_path / "seqs"
    folder.mkdir()
    (folder / "test.fa").write_text(">test, score=2\nAH/G\n>T=0.1\nCH/G\n")
    args = (tmp_path, {"test": {"B": "G", "A": "AH"}})
    assert sample.unpack(*args, {"test": {"B": [1], "A": [2]}}, 1) == [
        {"test": {"A": "CH", "B": "G"}}
    ]
    with pytest.raises(ValueError, match="fixed"):
        sample.unpack(*args, {"test": {"B": [1], "A": [1]}}, 1)


def test_checked_in_matrix():
    demo = Path(bias.__file__).parent / "example"
    meta = json.loads((demo / "manifest.json").read_text())
    assert meta["weights_sha256"] == bias.digest(bias.WEIGHTS)
    for f, h in meta["files"].items():
        assert bias.digest((demo / f).read_bytes()) == h
    seq = json.loads((demo / "current.json").read_text())["1XNB"]["A"]
    mat = json.loads((demo / "bias_by_res.jsonl").read_text())["1XNB"]["A"]
    assert len(seq) == len(mat) == 185
    assert all(
        len(row) == 21 and row[bias.AA.index(a)] == row[-1] == 0
        for a, row in zip(seq, mat, strict=True)
    )
    with (demo / "contrasts.csv").open() as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 185 * 19
    for r in rows:
        i = int(r["index1"]) - 1
        assert float(r["m2_delta_pp"]) == pytest.approx(bias.m2_delta(seq, i, r["candidate"]))
        assert mat[i][bias.AA.index(r["candidate"])] == float(r["bias"])
