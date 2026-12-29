"""Reconstruct all screened and unscreened proposal pools for post hoc diagnostics."""
from system_md import app,MD,os,Path,sys,load_domain
from launch import DOMAINS
import closure,torsions,numpy as np

def rebuild(data,runs,out,names):
    arrays={}
    for name in names:
        if name=='villin':
            g=app.GromacsGroFile(str(MD/'data/v1/warm.gro'))
            top=app.GromacsTopFile(str(MD/'data/v1/topol.top'),periodicBoxVectors=g.getPeriodicBoxVectors(),
                                    includeDir=os.environ['GMX_INC']).topology
        else:
            top,_=load_domain(data,name)
        methods=['adaptive','elastic','cross']
        if (runs/name/'bridge.npz').exists(): methods.append('bridge')
        for method in methods:
            for offset,suffix in enumerate(['','_b']):
                key=f'{name}_{method}_{22001+offset}'
                def capture(z,r,bad,worst,initial):
                    arrays[key]=z
                    arrays[key+'_eligible']=worst<=.05
                    if method=='elastic':
                        from moment import exchange
                        return exchange(z,r,bad,worst,initial)
                    return initial,np.full(len(initial),1./len(initial))
                with np.load(runs/name/(method+suffix+'.npz')) as a:
                    if method=='cross':
                        import crossing
                        raw,w,m=crossing.propose(top,a['x0'],64,8,22001+offset,capture=capture)
                    elif method=='bridge':
                        raw,w,m=torsions._propose(top,a['x0'],64,4,22001+offset,selector=capture)
                    else:
                        raw,w,m=closure.propose(top,a['x0'],64,4,22001+offset,selector=capture,elastic=method=='elastic')
                    np.testing.assert_allclose(raw,a['raw'],rtol=0,atol=1e-9)
                    np.testing.assert_array_equal(arrays[key][m['selected_ids']],a['raw'][:,a['ca']])
    np.savez_compressed(out/'pools.npz',**arrays)

if __name__=='__main__':
    rebuild(*map(Path,sys.argv[1:4]),sys.argv[4:] or DOMAINS+['villin'])
