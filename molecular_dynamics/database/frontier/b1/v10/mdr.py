"""Public read-only MDRepo MCP. Store no session IDs or credentials."""

from pathlib import Path
import sys, requests, json, hashlib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v9"))
from archive import write, now

url = "https://mdrepo.org/api/mcp"


def request(sess, op, params, seq, root):
    body = {"jsonrpc": "2.0", "method": op, "params": params}
    if seq:
        body["id"] = seq
    row = dict(
        time=now(),
        url=url,
        op=op,
        id=seq,
        name=params.get("name", ""),
        args=json.dumps(params.get("arguments", {})),
        status="",
        bytes="",
        sha256="",
        error="",
        detail="",
    )
    try:
        r = sess.post(url, json=body, timeout=40)
        row.update(
            status=r.status_code, bytes=len(r.content), sha256=hashlib.sha256(r.content).hexdigest()
        )
        if not r.ok:
            return row, {}
        if "Mcp-Session-Id" in r.headers:
            sess.headers["Mcp-Session-Id"] = r.headers["Mcp-Session-Id"]
        if not seq:
            return row, {}
        data = next((s[5:].strip() for s in r.text.splitlines() if s.startswith("data:")), r.text)
        result = json.loads(data)
        row["error"] = result.get("error", {}).get("code", "")
        ans = result.get("result", {})
        if op == "tools/list":
            row["detail"] = " ".join(k["name"] for k in ans["tools"])
        (root / ("mdr" + str(seq))).write_text(json.dumps(ans))
        return row, ans
    except Exception as e:
        row["error"] = type(e).__name__
        return row, {}


def inventory(root):
    sess = requests.Session()
    sess.headers["Accept"] = "application/json, text/event-stream"
    row, ans = request(
        sess,
        "initialize",
        dict(
            protocolVersion="2025-03-26",
            capabilities={},
            clientInfo={"name": "public-data-check", "version": "1.0"},
        ),
        1,
        root,
    )
    yield row
    if not ans:
        return
    sess.headers["MCP-Protocol-Version"] = ans["protocolVersion"]
    yield request(sess, "notifications/initialized", {}, 0, root)[0]
    row, ans = request(sess, "tools/list", {}, 2, root)
    yield row
    if not ans:
        return
    jobs = [
        ("search_simulations", q)
        for q in [
            dict(query="1kwgA03"),
            dict(pdb="1KWG"),
            dict(uniprot="O69315"),
            dict(query="1kwg", agent_imported=True),
            dict(query="1kwg", software="ACEMD"),
        ]
    ]
    jobs += [("get_simulation", dict(id=str(i))) for i in [40963, 40965, 40967, 40969, 40971]]
    jobs += [("prepare_download", dict(ids=["40963", "40965"]))]
    for i, (name, args) in enumerate(jobs, 3):
        rec, res = request(sess, "tools/call", dict(name=name, arguments=args), i, root)
        if res:
            rec.update(error=res.get("isError", False))
        yield rec


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    write(out, list(inventory(root)))
