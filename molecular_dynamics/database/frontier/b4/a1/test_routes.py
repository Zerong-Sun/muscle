"""Read-only checks on public cases, numerical model, and held-out samples."""
import routes as m
import verify as v
import hashlib
import json
import unittest
from pathlib import Path
import numpy as np


class TestPaths(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case_list = m.cases()
        cls.arrays = np.load(v.R/"observations.npz")

    @classmethod
    def tearDownClass(cls):
        cls.arrays.close()

    def test_sources_cost_and_scope(self):
        self.assertEqual({t["task"] for t in self.case_list},{"path"})
        self.assertEqual(len(self.case_list),6)
        self.assertFalse(v.read("failures"))
        for fname,program in (("cost.json",m),("review_cost.json",v)):
            info = json.loads((v.R/fname).read_bytes())
            self.assertEqual(info["script"],hashlib.sha256(Path(program.__file__).read_bytes()).hexdigest())
        self.assertEqual(hashlib.sha256((m.ROOT/"REVIEW.md").read_bytes()).hexdigest(),v.PLAN)
        info = json.loads((v.R/"cost.json").read_bytes())
        self.assertEqual(info["trials"],6*3*(9*96+5*512))
        self.assertEqual(info["conditioned_paths"],6*5*512)
        self.assertEqual(info["proposals"],sum(int(r["steps"]) for k in ["pilot","holdout"] for r in v.read(k)))
        self.assertLess(sum(f.stat().st_size for f in m.ROOT.rglob("*") if f.is_file()),25_000_000)

    def test_path_geometry_and_controls(self):
        n = self.arrays
        for c in self.case_list:
            a,b = m.align(np.asarray(c["a_nm"]),np.asarray(c["b_nm"]))
            energy = {r["route"]:float(r["energy_sum"]) for r in v.read("geometry") if r["case"]==c["id"]}
            self.assertEqual(energy["free"],min(energy.values()))
            for k in [*m.MID,"free"]:
                prefix = c["id"]+"_"+k
                nodes = n[prefix+"_index"]
                self.assertTrue(np.isin(np.diff(nodes),[1,m.W]).all())
                self.assertTrue(np.array_equal(m.IJ[nodes].sum(1),np.arange(81)))
                if k in m.MID:
                    self.assertEqual(tuple(m.IJ[nodes[m.S]]),m.MID[k])
                for suffix,size in (("_xyz",81),("_display",c["length"])):
                    x = n[prefix+suffix]
                    self.assertEqual(x.shape,(size,len(a),3))
                    np.testing.assert_allclose(x[[0,-1]],[a,b],atol=1e-10,rtol=0)
                    low,high,dist,_,_ = m.distances(a,b,x)
                    self.assertTrue(low.min()>=.28 and high.max()<=.42 and dist.min()>=.30)

    def test_flat_symmetric_chain(self):
        ok = np.ones(len(m.IJ),bool)
        _,_,T,pi = m.metropolis(np.zeros(len(ok)),ok)
        A,B = m.cores(8)
        q,_ = m.exact(T,ok,A,B)
        np.testing.assert_allclose(q,1-q[::-1],atol=1e-10,rtol=0)
        np.testing.assert_allclose(q[m.IJ.sum(1)==40],.5,atol=1e-10,rtol=0)
        joint,_ = v.section_law(T,pi,q,A,B,ok)
        np.testing.assert_allclose(joint,joint[::-1,::-1],atol=1e-10,rtol=0)

    def test_no_hit_is_not_success(self):
        out = np.zeros(100,dtype=int)
        row = m.stats(out,np.full(len(out),m.TMAX))
        self.assertEqual((row["ci_lo"],row["ci_hi"],row["passed"]),(0,1,0))

    def test_seed_replay_and_harmonic_residual(self):
        for i,c in enumerate(self.case_list):
            a,b = m.align(np.asarray(c["a_nm"]),np.asarray(c["b_nm"]))
            x,e,d,ok = m.build(a,b)
            dst,acc,T,pi = m.metropolis(e+6*d,ok)
            np.testing.assert_allclose(T.sum(axis=1),1,atol=1e-14,rtol=0)
            F = T.multiply(pi[:,None])
            self.assertLess(abs(F-F.T).max(),1e-13)
            A,B = m.cores(8)
            base = c["id"]+"_main"
            q = self.arrays[base+"_q"]
            self.assertLess(abs(T@q-q)[ok&~(A|B)].max(),1e-11)
            for j,lane in enumerate(m.MID):
                key = base+"_"+lane
                p = self.arrays[c["id"]+"_"+lane+"_index"]
                shots,times = self.arrays[key+"_pilot"]
                choices = []
                for node,row in zip(m.TEST,shots):
                    pending = np.count_nonzero(row==0)
                    choices.append((abs(row.sum())/(2*len(row)),pending,abs(node-m.S),node))
                chosen = min(choices)[-1]
                original = next(t for t in v.read("holdout") if t["case"]==c["id"]
                                and t["scenario"]=="main" and t["route"]==lane)
                self.assertEqual(int(original["node"]),chosen)
                out,t = m.fire([p[chosen]],m.BUDGET,m.rng(i,2,0,j,chosen),dst,acc,A,B)
                np.testing.assert_array_equal(np.stack([out[0],t[0]]),self.arrays[key+"_shots"])
                self.assertTrue(np.all(t[out==0]==m.TMAX))
                self.assertEqual(float(original["q_exact"]),q[p[chosen]])
                for tag,value in m.stats(out[0],t[0]).items():
                    self.assertEqual(float(original[tag]),value)

    def test_conditional_counts_and_exact_law(self):
        review = v.read("review")
        self.assertEqual(len(review),42)
        for r in review:
            self.assertLess(float(r["capacity_relative_error"]),1e-10)
            self.assertAlmostEqual(sum(float(r["first_"+j]) for j in m.MID),1,places=11)
            self.assertAlmostEqual(sum(float(r[j+"_to_"+k]) for j in m.MID for k in m.MID),1,places=11)
        for r in v.read("channels"):
            f,l,done = self.arrays[r["case"]+"_"+r["scenario"]+"_cross"]
            complete = done==1
            self.assertEqual(np.count_nonzero(~complete),int(r["incomplete"]))
            for i,j in enumerate(m.MID):
                for k,h in enumerate(m.MID):
                    n = ((m.category(f[complete])==i)&(m.category(l[complete])==k)).sum()
                    self.assertEqual(n,int(r[j+"_to_"+h]))
            self.assertAlmostEqual(sum(float(r["flux_"+j]) for j in m.MID),1,places=9)


if __name__=="__main__":
    unittest.main(verbosity=2)
