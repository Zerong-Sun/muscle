"""Extract independent source columns in a local audit workspace. No publisher images are copied."""

import csv
import hashlib
import sys
import zipfile
from pathlib import Path

HOME = Path(__file__).resolve().parent
B = HOME.parents[1] / "ph_window_runs/B"


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


def write(p, rows):
    with (HOME / p).open("w", encoding="utf-8-sig", newline="") as fp:
        w = csv.DictWriter(
            fp, list(dict.fromkeys(k for row in rows for k in row)), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def harvest(root):
    files = {r["file"]: r for r in read(HOME / "source_files.csv")}
    for k in ("del.zip", "Figure9a.csv", "Figure9b.csv", "Figure10a.csv", "Figure10b.csv"):
        assert sha(root / k) == files[k]["sha256"]
    rows = []
    with zipfile.ZipFile(root / "del.zip") as archive:

        def records(name):
            return [
                line
                for line in csv.reader(archive.read(name).decode("utf-8-sig").splitlines())
                if line
            ]

        for item in read(B / "albumin_data.csv"):
            if item["lambda_nm"]:
                continue
            table = records(item["source_file"])
            line = table[int(item["data_row"]) - 1]
            assert "Dmax" in table[0][10] and "Guinier" in table[0][3]
            assert line[:5] == [
                ("#" if "source_commented" in item["flag"] else "") + item["ph"],
                item["raw_clock"],
                item["frame"],
                item["rg_nm"],
                item["rg_error_nm"],
            ]
            rows.append(
                dict(
                    arm=item["arm"],
                    file=item["source_file"],
                    line=item["data_row"],
                    ph=item["ph"],
                    raw_time=item["raw_clock"],
                    minutes=item["clock_min"],
                    flag=item["flag"],
                    rg_nm=line[3],
                    rg_err=line[4],
                    dmax_nm=line[10],
                    gnom_fit_quality=line[17],
                    matrix="time_course",
                )
            )
        folder = "SelectedData/HdT5_HCl/"
        # Compare the summary table against each individual file. The zero-acid
        # reference is commented in the summary, so preserve but withhold it.
        summary = folder + "HdT5_HCl_SAXSanalysis.csv"
        separate = [
            n
            for n in archive.namelist()
            if n.startswith(folder) and n.endswith("_SAXSanalysis.csv") and n != summary
        ]
        assert len(separate) == 5
        for i, line in enumerate(records(summary)[1:], 2):
            (corresponding,) = [n for n in separate if records(n)[1][1:5] == line[1:5]]
            assert records(corresponding)[1][1:] == line[1:]
            discrepancy = records(corresponding)[1][0] != line[0].strip("#")
            if discrepancy:
                assert float(records(corresponding)[1][0]) - float(line[0]) == 1.0
            rows.append(
                dict(
                    arm=corresponding.split("/")[-3],
                    file=summary,
                    line=i,
                    ph=line[0].strip("#"),
                    raw_time=line[1],
                    minutes="",
                    flag="source_commented"
                    if line[0].startswith("#")
                    else "ph_conflict"
                    if discrepancy
                    else "",
                    rg_nm=line[3],
                    rg_err=line[4],
                    dmax_nm=line[10],
                    gnom_fit_quality=line[17],
                    matrix="static_hcl",
                    crosscheck=corresponding,
                )
            )
    assert len(rows) == 102
    write("albumin_audit.csv", rows)
    profiles = []
    for panel in ("a", "b"):
        for fig in (9, 10):
            name = f"Figure{fig}{panel}.csv"
            with (root / name).open(encoding="latin1", newline="") as fp:
                table = list(csv.reader(fp, delimiter=";"))
            if fig == 9:
                assert all("mean" in table[0][k] for k in (6, 14, 22))
                assert all(table[1][k] == "FF" for k in (7, 15, 23))
                cols = [(6, 7, "baseline"), (14, 15, "during"), (22, 23, "returned")]
                endpoint = "frozen_fraction"
            else:
                assert "Diameter" in table[1][0] and "Volume fraction" in table[1][3]
                cols = [(0, 1, "baseline"), (0, 3, "during")]
                endpoint = "volume_fraction"
            for x, y, stage in cols:
                prev = None
                for number, line in enumerate(table[2:], 3):
                    if not line or not line[x]:
                        continue
                    value = float(line[y])
                    assert 0 <= value <= 1
                    if prev:
                        assert float(line[x]) < prev[0] if fig == 9 else float(line[x]) > prev[0]
                    flag = "nonmonotone_mean" if prev and fig == 9 and value < prev[1] else ""
                    profiles.append(
                        dict(
                            file=name,
                            line=number,
                            x_col=x + 1,
                            y_col=y + 1,
                            stage=stage,
                            axis="temperature_c" if fig == 9 else "diameter_nm",
                            coordinate=line[x],
                            endpoint=endpoint,
                            mean=line[y],
                            sd=line[y + 1] if fig == 10 else "",
                            flag=flag,
                        )
                    )
                    prev = (float(line[x]), value)
    assert len(profiles) == 687
    write("aux_profiles.csv", profiles)


if __name__ == "__main__":
    harvest(Path(sys.argv[1]))
