"""Reuse the frozen v4 A-only runner and v1 post-freeze judge without changing either."""
from datetime import datetime
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
V4=HERE.parent/"v4"
sys.path.insert(0,str(V4))
import stage
import judge_runs

def checked():
    p=V4/"protocol.json"
    assert stage.sha(p)=="65f172a52528e452429da49ecc93bba2e491a9234347fdbece24bc28825e2ff2"
    cfg=json.loads(p.read_text())
    for name,h in cfg["files"].items():
        assert stage.sha(V4/name)==h
    return cfg["methods"]

def write(p,obj):
    with p.open("x") as f:
        json.dump(obj,f,indent=2)
        f.write("\n")

def public(folder):
    return {p.name:stage.sha(p) for p in sorted((folder/"public").glob("*.npy"))}

def main(op,folder,out):
    methods=checked()
    locks=HERE/"locks.json"
    if op=="lock":
        write(locks,dict(when=datetime.now().astimezone().isoformat(),code=stage.sha(Path(__file__)),
            exam=stage.sha(folder/"exam/seal.sha256"),reserve=stage.sha(folder/"reserve/seal.sha256"),
            inputs=public(folder/"exam"),methods=methods,protocol=stage.sha(V4/"protocol.json")))
        return
    lock=json.loads(locks.read_text())
    assert lock["methods"]==methods and lock["code"]==stage.sha(Path(__file__))
    assert public(folder)==lock["inputs"] and len(lock["inputs"])==5
    stage.PANELS["exam"]=folder.resolve()
    if op=="predict":
        out.mkdir(parents=True,exist_ok=False)
        for m in methods:
            stage.run("exam",m,out/m)
        write(out/"receipts.json",dict(when=datetime.now().astimezone().isoformat(),lock=stage.sha(locks),
             hashes={m:stage.sha(out/m/"freeze.json") for m in methods}))
        return
    assert op=="score" and stage.sha(folder/"seal.sha256")==lock["exam"]
    receipt=json.loads((out/"receipts.json").read_text())
    assert receipt["lock"]==stage.sha(locks)
    assert receipt["hashes"]=={m:stage.sha(out/m/"freeze.json") for m in methods}
    for m in methods:
        judge_runs.judge("exam",m,out/m,receipt["hashes"][m],lock["exam"])

if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]))
