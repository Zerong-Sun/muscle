"""Retry Zenodo metadata and inspect the additional small archive in memory."""

from retry import save, fetch, Path, sys, time, json, hashlib, records
import io, zipfile


def retry():
    for k in [24680907, 24715518]:
        r, d = fetch("https://zenodo.org/api/records/" + str(k))
        if r["status"] == "200":
            data = json.loads(d)
            r["n"] = len(data["files"])
            r["title"] = " | ".join(x["key"] + " " + x["checksum"] for x in data["files"])
        yield r
        time.sleep(5)


def inspect(out):
    item = records(out / "versions.csv")[0]
    r, d = fetch("https://zenodo.org/records/24499282/files/" + item["name"] + "?download=1")
    if r["status"] == "200":
        assert "md5:" + hashlib.md5(d).hexdigest() == item["checksum"]
        with zipfile.ZipFile(io.BytesIO(d)) as z:
            r["n"] = len(z.namelist())
            r["title"] = str(sum(f.file_size for f in z.infolist())) + " uncompressed bytes"
            assert sum(f.file_size for f in z.infolist()) < 200000000
            for field, key in [
                ("domain", b"1kwga03"),
                ("structure", b"1kwg"),
                ("protein", b"o69315"),
                ("mdcath", b"mdcath"),
            ]:
                r[field] = sum(
                    key in f.filename.lower().encode() or key in z.read(f).lower()
                    for f in z.infolist()
                )
    yield r


if __name__ == "__main__":
    out = Path(sys.argv[1])
    save(out / "followup.csv", retry())
    save(out / "zip.csv", inspect(out))
