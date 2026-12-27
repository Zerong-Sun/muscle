"""Offline consistency checks for the v1 experiment and Markdown navigation."""
from pathlib import Path
import csv, json, re, shutil, subprocess, sys, tempfile, hashlib
root=Path(__file__).resolve().parents[1]
d=root/'results/v1'
for path in (root/'src').glob('*.sh'):
    subprocess.run(['sh','-n',path],check=True)
for line in (root/'data/v1/SHA256SUMS').read_text().splitlines():
    checksum,name=line.split()
    assert hashlib.sha256((root/'data/v1'/name).read_bytes()).hexdigest()==checksum
gro=(root/'data/v1/warm.gro').read_text().splitlines()
assert int(gro[1])==8867==len(gro)-3 and all(len(x)>=68 for x in gro[2:-1])
with tempfile.TemporaryDirectory() as tmp:
    copy=Path(tmp)/'data'
    shutil.copytree(d,copy)
    subprocess.run([sys.executable,root/'src/summarize.py',copy],check=True)
    for name in ['allocation.csv','sampling.csv','runs.csv','forces.csv','windows.csv']:
        assert (copy/name).read_bytes()==(d/name).read_bytes(),name
def rows(name):return list(csv.DictReader((d/name).open()))
for name,engine in [('allocation.csv','gmx'),('allocation.csv','omm'),('sampling.csv',None)]:
    share=sum(float(x['share_pct']) for x in rows(name) if x.get('engine')==engine)
    assert abs(share-100)<.01,share
assert sum(int(x['samples']) for x in rows('sampling.csv'))==28727
assert all(len(v)==15 for v in json.loads((d/'groups.json').read_text()).values())
assert len(rows('runs.csv'))==7
for r in rows('runs.csv'):
    assert 0<float(r['loop_s'])<=float(r['real_s']) and float(r['peak_rss_MiB'])>0
    if not r['case'].startswith('run'):
        txt=(d/(r['case']+'.txt')).read_text()
        table=txt.split('Ranks Threads')[1].split(' Total ')[0]
        vals=[line.split() for line in table.splitlines() if re.search(r'\d+\.\d+ *$',line)]
        assert abs(sum(float(v[-1]) for v in vals)-100)<0.5
        assert abs(sum(float(v[-3]) for v in vals)-float(r['loop_s']))<.02
links=0
for md in root.rglob('*.md'):
    for link in re.findall(r'\]\(([^)]+)\)',md.read_text()):
        if link.startswith('https://'):continue
        file,_,anchor=link.partition('#')
        path=md.parent/file if file else md
        assert path.exists(),(md,link)
        if anchor:assert 'id="'+anchor+'"' in path.read_text(),link
        links+=1
print('v1 OK: inputs, 7 runs, time and allocation shares, recomputed CSVs,',links,'local links')
