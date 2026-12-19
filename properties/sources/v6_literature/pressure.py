"""Reported WPI properties. Dynamic processing and static simulation stay separate."""

import re

from measurements import ROOT, tables, write


def physics():
    pm = "PMC9689503"
    matrix = tables(pm)
    order = ["native", "DHP", "thermal", "DHP_then_thermal", "thermal_then_DHP"]
    prefix = ["", "P", "T", "P7T", "T7P"]
    endpoints = [
        ("diameter", "nm"),
        ("zeta_potential", "mV"),
        ("surface_hydrophobicity", "x10^6"),
        ("fluorescence_intensity", "x10^6"),
        ("peak_wavelength", "nm"),
    ]
    assert len(matrix) == 5
    for idx, t in enumerate(matrix):
        assert len(t) == 7 and t[1][1:] == [prefix[idx] + str(ph) for ph in (3, 5, 7)]
        for j, ph in enumerate([3, 5, 7], 1):
            for line, (metric, unit) in zip(t[2:], endpoints, strict=True):
                raw = line[j]
                m = re.fullmatch(r"([−\-]?[0-9.]+)\s*±\s*([0-9.]+)\s*([a-z]*)", raw)
                if not m:
                    raise ValueError(raw)
                yield dict(
                    pmcid=pm,
                    material="WPI 9400",
                    sample=t[1][j],
                    order=order[idx],
                    sample_ph=ph,
                    first_stage_ph=7 if idx > 2 else "",
                    second_stage_ph=ph if idx > 2 else "",
                    dynamic_mpa=100 if idx in (1, 3, 4) else "",
                    thermal_c=85 if idx in (2, 3, 4) else "",
                    thermal_min=15 if idx in (2, 3, 4) else "",
                    metric=metric,
                    unit=unit,
                    raw=raw,
                    mean=m[1].replace("−", "-"),
                    sd=m[2],
                    replicates=3,
                    significance_letter=m[3],
                    locator=f"Table {idx + 1} col {j + 1} {line[0]}",
                    status="mixture_physics_only",
                )


if __name__ == "__main__":
    write(ROOT / "physics.csv", physics())
