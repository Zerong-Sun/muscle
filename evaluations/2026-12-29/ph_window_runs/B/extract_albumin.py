"""Extract only selected coordinate fields from the authors' CC BY 4.0 data archive.

Archive https://doi.org/10.5281/zenodo.13169259 ; Del Giudice et al. 2024.
Read in memory; never execute contents or unpack the archive to the worktree.
"""

import csv
import hashlib
import io
import re
import sys
import urllib.request
import zipfile
from collections import Counter
from pathlib import Path

URL = "https://zenodo.org/api/records/13169259/files/DataInPlots.zip/content"
CHECKSUM = "684915ee112674983213776a1e3e323228189cde5a24f3d1dd7984731f705cdf"
HOME = Path(__file__).resolve().parent


def extract(data, target):
    if hashlib.sha256(data).hexdigest() != CHECKSUM:
        raise ValueError("Check source version before updating the snapshot.")
    z = zipfile.ZipFile(io.BytesIO(data))
    files = sorted(
        k
        for k in z.namelist()
        if re.fullmatch(
            r"SelectedData/(InitialStocks/)?[BH][df]T[0-9]+(_NAA[0-9]+mM|_stock)/Subtracted/.+_SAXSanalysis.csv",
            k,
        )
    )
    assert len(files) == 14

    def lines(k):
        return list(csv.reader(z.read(k).decode("utf-8-sig").splitlines()))

    out = []
    for k in files:
        name = k.split("/")[-3]
        prep = name.split("_")[0]
        is_stock = name.endswith("_stock")
        sa = lines(k)
        assert sa[0][3].startswith("(4)Rg - Guinier") and sa[0][4].startswith("(5)RgErr")
        if not is_stock:
            ks = lines(k.replace("_SAXSanalysis", "_KratkySumFit"))
            assert ks[0][4] == "(5)Sum(Kratky)/Max"
            assert [r[:3] for r in sa[1:]] == [r[:3] for r in ks[1:]]
            assert all(float(a[1]) < float(b[1]) for a, b in zip(sa[1:-1], sa[2:], strict=True))
        else:
            assert len(sa) == 2
        for j, r in enumerate(sa[1:], 1):
            flags = []
            if r[0].startswith("#"):
                flags.append("source_commented")
            if name.endswith("80mM") and float(r[1]) > 10:
                flags.append("offline_ph_after_10min")
            if name == "HdT10_NAA40mM" and 7 + 26 / 60 <= float(r[1]) <= 7 + 40 / 60:
                flags.append("possible_bubble_window")
            out.append(
                dict(
                    source_file=k,
                    data_row=j + 1,
                    configuration=prep,
                    arm=name,
                    clock_min="" if is_stock else r[1],
                    raw_clock=r[1],
                    frame=r[2],
                    ph=r[0].lstrip("#"),
                    rg_nm=r[3],
                    rg_error_nm=r[4],
                    kratky_over_max="" if is_stock else ks[j][4],
                    flag="|".join(flags),
                )
            )
    (f,) = [k for k in z.namelist() if k.endswith("FLmaxCORR_pH.csv")]
    data = lines(f)
    assert data[0][2] == "(3)FLUO max lambda" and data[0][5] == "(6) pH"
    for j, r in enumerate(data[1:], 2):
        out.append(
            dict(
                source_file=f,
                data_row=j,
                configuration="HdT5",
                arm="HdT5_NAA20mM_FL",
                clock_min=r[0],
                raw_clock=r[0],
                ph=r[5],
                lambda_nm=r[2],
                flag="ph_missing" if not r[5] else "",
            )
        )
    assert len(out) == 139
    with target.open("w", encoding="utf-8-sig", newline="") as fp:
        w = csv.DictWriter(fp, list(out[0]) + ["lambda_nm"], lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(len(out), Counter(r["flag"] for r in out))


if __name__ == "__main__":
    data = (
        Path(sys.argv[1]).read_bytes()
        if len(sys.argv) > 1
        else urllib.request.urlopen(URL, timeout=150).read()
    )
    target = Path(sys.argv[2]) if len(sys.argv) > 2 else HOME / "albumin_data.csv"
    extract(data, target)
