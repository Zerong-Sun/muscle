"""Inspect only the central directory of the earlier Boltz-Jump deposit."""

import io, re, subprocess, sys, zipfile, hashlib
from retry import Path, save


def directory():
    size = 4194304
    for url in [
        "https://zenodo.org/records/24715518/files/ensembles_atlas_mdcath.zip?download=1",
        "https://zenodo.org/api/records/24715518/files/ensembles_atlas_mdcath.zip/content",
    ]:
        a = subprocess.run(
            [
                "curl",
                "-sSL",
                "--max-time",
                "50",
                "--max-filesize",
                str(size),
                "-D",
                "-",
                "--range",
                f"-{size}",
                url,
            ],
            capture_output=True,
        )
        row = dict(
            url=url,
            status=a.returncode,
            byte_range="",
            sha="",
            entries="",
            domain="",
            pdb="",
            protein="",
        )
        m = re.search(rb"content-range: bytes (\d+)-(\d+)/(\d+)", a.stdout, re.I)
        if not a.returncode and m:
            start, end, total = map(int, m.groups())
            assert end == total - 1 and total - start == size
            d = a.stdout[-size:]
            row.update(status=206, byte_range=m[0].decode(), sha=hashlib.sha256(d).hexdigest())
            with zipfile.ZipFile(io.BytesIO(d)) as z:
                names = [k.lower() for k in z.namelist()]
                row.update(
                    entries=len(names),
                    domain=sum("1kwga03" in k for k in names),
                    pdb=sum("1kwg" in k for k in names),
                    protein=sum("o69315" in k for k in names),
                )
            yield row
            break
        else:
            codes = re.findall(rb"HTTP/\S+ (\d+)", a.stdout[:2000])
            if codes:
                row["status"] = codes[-1].decode()
            yield row


if __name__ == "__main__":
    save(Path(sys.argv[1]) / "directory.csv", directory())
