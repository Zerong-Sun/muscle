"""Offline checks of pre-FFT hashes, source-level update counts and integer ranges."""
import numpy as np
from tasks import verify, MODES
from panels16 import GRID
from readgrid import bits, decode, digest, WIDTH, SIZE
from stats14 import read,write
from collisions import read_inputs

def arithmetic():
    # Each anchor has five distinct cells per axis. One particle contributes
    # at most once to a given cell. The two planes are independent modulo 2^32.
    _,q=read_inputs()
    assert np.count_nonzero(q>0)==5882 and np.count_nonzero(q<0)==2985
    assert 8867*131071<2**31 and 60000*32768<2**31
    assert 8192*262143<2**31 and 8193*262143>=2**31
    rng=np.random.default_rng(16101)
    boundary=np.arange(-16384,16385,dtype=np.float32)*np.float32(2.**-16)
    v=np.r_[boundary,np.nextafter(boundary,np.float32(-np.inf)),np.nextafter(boundary,np.float32(np.inf)),
            rng.uniform(-16,16,100000).astype(np.float32),
            np.ldexp(rng.uniform(-1,1,100000).astype(np.float32),rng.integers(-40,5,100000))]
    expected=np.trunc(v.astype(np.float64)*2**32).astype(np.int64)
    for b in [17,18]:
        x=v*np.float32(2.**(32-b))
        high=np.trunc(x).astype(np.int32)
        low=np.trunc((x-high.astype(np.float32))*np.float32(2.**b)).astype(np.int32)
        assert np.array_equal((high.astype(np.int64)<<b)+low,expected)
        assert (abs(low)<2**b).all() and (low.astype(float)*v>=0).all()
        assert np.any((low==0)&(high!=0)) and np.any((high==0)&(low!=0))
        # Random subgroups, local signed cancellations and unsigned partial wraps.
        chunks=rng.permutation(len(v))[:128*128].reshape(128,128)
        def merge(word):
            tiled=word[chunks].view(np.uint32).reshape(128,16,8).sum(axis=2,dtype=np.uint32)
            return tiled.sum(axis=1,dtype=np.uint32).view(np.int32).astype(np.int64)
        assert np.array_equal((merge(high)<<b)+merge(low),expected[chunks].sum(axis=1))
    # All supported shapes have injective local-to-grid wrap except slab,
    # where one particle still touches distinct points on each axis.
    for layout in MODES.values():
        if not layout:
            continue
        _,a,b,c,h,w=layout
        assert w%32==0 and 0<w<=256 and 42%a==40%b==36%c==0
        assert (a+4+2*h)*(b+4+2*h)*(c+4+2*h)*8 <= 32768
        assert (SIZE//(a*b*c))*65536+SIZE<2**31
    return len(v)

def updates(src,out):
    data=read(src/'updates.csv')
    arms=['V14']+GRID
    assert len(data)==137*len(arms)
    rows=[]
    for arm in arms:
        log=src/f'grid_{arm}.log'
        verify(log,arm,True)
        if bits(arm)==18:
            assert 'SIGN16 5882 2985' in log.read_text()
        records=[r for r in data if r['arm']==arm]
        assert len(records)==137
        for i,r in enumerate(records):
            assert int(r['bits'])==bits(arm) and int(r['call'])==i
            assert r['phase']==('NVE' if i<97 else 'jump')
        hashes=[r['grid_sha256'] for r in records]
        if arm=='V14':
            control=hashes
            assert hashes[0]==hashes[1] and len(set(hashes[:97]))==96
        assert hashes==control
        with np.load(src/f'grid_{arm}.npz') as f:
            sample=f['raw']
            assert sample.shape==(5,WIDTH) and np.array_equal(f['indices'],[0,31,32,96,98])
            for row,i in zip(sample,f['indices']):
                assert digest(decode(row,arm))==control[i]
                assert list(row[:4])==[int(records[i][k]) for k in ('terms','local','low_updates','high_updates')]
        if arm=='V14':
            continue # Uninstrumented control has no counters.
        counts=np.array([[int(r[k]) for k in ('terms','local','low_updates','high_updates')] for r in records])
        if arm=='linear':
            reference=counts[:,0]
            assert (counts[:,0]==counts[:,2]).all() and (counts[:,0]==counts[:,3]).all()
        t,l,lo,hi=counts.T
        assert np.array_equal(t,reference) and np.all((t>0)&(l<=t)&(l>=0)&(lo<=t)&(hi<=t))
        assert np.all((t<=8867*125)&(lo>0)&(hi>0))
        for phase,sub in [('NVE',counts[:97]),('jump',counts[97:])]:
            terms,local,low,high=sub.mean(axis=0)
            rows.append([arm,phase,len(sub),terms,local,100*local/terms,low,high,low+high,
                         100*(1-(low+high)/(2*terms)),len(sub)*SIZE])
    write(out/'atomics.csv','arm phase calls terms local local_pct low high global_updates saved_pct matched_cells',rows)
