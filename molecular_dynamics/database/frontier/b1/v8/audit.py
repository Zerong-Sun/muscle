"""Inspect downloaded files locally. Record counts and fingerprints only."""

import xml.etree.ElementTree as ET
import zipfile

import fitz
from bs4 import BeautifulSoup
from literature import Path, hashlib, save, sys


def scan(root):
    for name in (
        "3206723-cloud",
        "3206723-extra",
        "3391139-full",
        "5743082-dtu",
        "8862438-extra",
        "8862438-compare0",
        "11604666-retry",
        "12627665-0-0",
        "12627665-1-0",
        "12393515-0-0",
        "11952339-last",
    ):
        alternatives = {
            "11604666-retry": ["11604666-0-0", "11604666-0-1"],
            "12627665-0-0": ["12627665-0-1"],
            "12627665-1-0": ["12627665-1-1"],
            "8862438-compare0": ["8862438-compare1", "8862438-compare2"],
        }
        path = root / name
        for alt in alternatives.get(name, []):
            if path.exists() and path.stat().st_size > 0:
                break
            path = root / alt
        name = path.name
        raw = path.read_bytes()
        if name.endswith(
            ("-extra", "-compare0", "-compare1", "-compare2", "-last", "-dtu", "-0", "-1", "-retry")
        ):
            if name.startswith("8862438"):
                assert zipfile.is_zipfile(path), name
            else:
                assert raw.startswith(b"%PDF") and b"%%EOF" in raw[-1024:], name
        if name == "11952339-last":
            assert len(raw) == 17363766, name
        pages = embedded = links = ""
        if raw.startswith(b"%PDF"):
            doc = fitz.open(stream=raw, filetype="pdf")
            pages = len(doc)
            embedded = doc.embfile_count()
            chunks = [p.get_text() for p in doc]
            text = " ".join(chunks)
            links = " ".join(str(k + 1) for k, txt in enumerate(chunks) if "1kwg" in txt.lower())
        elif zipfile.is_zipfile(path):
            with zipfile.ZipFile(path) as z:
                body = ET.fromstring(z.read("word/document.xml"))
                text = " ".join(body.itertext())
                embedded = sum(f.startswith("word/embeddings/") for f in z.namelist())
                pages = sum(f.startswith("word/media/") for f in z.namelist())
        else:
            doc = BeautifulSoup(raw, "xml" if name.endswith("cloud") else "html.parser")
            text = doc.get_text(" ", strip=True)
            links = " ".join(
                sorted(
                    set(
                        h
                        for tag in doc.find_all(["media", "a"])
                        if (h := tag.get("xlink:href", tag.get("href", "")))
                        and (tag.name == "media" or "/bin/" in h)
                    )
                )
            )
        normalized = " ".join(text.lower().split())
        assert len(normalized) > 300
        if name in ("3206723-cloud", "3206723-extra", "3391139-full", "5743082-dtu"):
            assert "1kwg" in normalized, name
        if name == "8862438-extra":
            assert "antarctic halophilic" in normalized and "laye" in normalized
        yield dict(
            file=name,
            bytes=len(raw),
            normalized_sha256=hashlib.sha256(normalized.encode()).hexdigest(),
            sha256=hashlib.sha256(raw).hexdigest(),
            chars=len(normalized),
            pages_or_media=pages,
            embedded=embedded,
            attachments_or_pdb_pages=links,
            **{
                term: normalized.count(term)
                for term in (
                    "1kwg",
                    "1kwga03",
                    "o69315",
                    "mdcath",
                    "trajectory",
                    "acemd",
                    "restart",
                    "molecular dynamics",
                )
            },
        )


if __name__ == "__main__":
    save(Path(sys.argv[2]), list(scan(Path(sys.argv[1]))))
