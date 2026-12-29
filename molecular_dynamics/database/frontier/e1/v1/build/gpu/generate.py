"""Patch the pinned V17 build for one fixed Villin BCC configuration."""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE/'near'),str(HERE.parent/'mesh')]
from near import patch
from model import Model, L, Q

ARMS={'rect':((32,30,24),.70),'cube':((32,32,32),.70),'thin':((32,30,26),.675)}
def block(s,left,right,t):
    i=s.index(left)
    j=s.index(right,i)
    return s[:i]+t+s[j:]

def packed(m):
    # Real-space inverse FFT in OpenMM is unnormalized. The two grids are
    # distinct on input. Store the projection for nonnegative x planes.
    nx,ny,nz=m.n
    size=int(m.n.prod())
    ids=np.arange(size).reshape(tuple(m.n))[:nx//2+1]
    i,j,k=np.indices(ids.shape)
    mirror=(((-i)%nx)*ny+(-j)%ny)*nz+(-k)%nz
    p=np.where(k<=nz//2,ids,mirror)
    key=np.unravel_index(p,m.n)
    d=m.diag[key]/size
    h=m.off[key]/size
    h=np.where(k<=nz//2,h,h.conj())
    z=np.stack([d+h.imag,d-h.imag,h.real,mirror.astype(np.int32).view(np.float32)],axis=-1).astype(np.float32)
    assert np.array_equal(z[:,:,:,3].view(np.int32),mirror)
    # Independent algebra check against two separate real FFTs.
    a,b=np.random.default_rng(18).normal(size=(2,*m.n))
    x,y=np.fft.rfftn([a,b],axes=(1,2,3))
    ref=np.fft.irfftn([m.diag*x+m.off*y,m.diag*y+m.off.conj()*x],axes=(1,2,3))
    Z=np.fft.fftn(a+1j*b).flatten()
    out=np.empty_like(Z)
    mask=ids<=mirror
    u,v=ids[mask],mirror[mask]
    assert len(np.unique(np.r_[u,v]))==size
    g=z[mask]
    out[u]=g[:,0]*Z[u]+1j*g[:,2]*Z[v].conj()
    out[v]=g[:,1]*Z[v]+1j*g[:,2]*Z[u].conj()
    result=size*np.fft.ifftn(out.reshape(m.n))
    assert np.linalg.norm(result-ref[0]-1j*ref[1])<1e-6*np.linalg.norm(ref)
    return z

def generate(arm):
    dest=Path(arm)
    m=Model(*ARMS[arm])
    x,y,z=m.n
    green=packed(m)
    green.tofile(dest/'green.bin')
    common=Path('gen/Gather.cpp').read_text()
    nb=Path('gen/ScaledNB.cpp').read_text()
    assert sha256(common.encode()).hexdigest()=='705bb743def6e5ba71c31e5ca04ed8f38a12ccc99d87bed54a723c3c193e67f9'
    assert sha256(nb.encode()).hexdigest()=='b75c40af8fcb7ff132c270b2bff5d75d675cf86f19a11d2afb2220c9bb2a7428'
    s,nb=patch(common,nb,m)
    (dest/'List.cpp').write_text(nb)
    # Reuse V17's context/integrator and the plugin's force and energy buffers.
    # No PME stream or charge changes on this fixed orthorhombic test system.
    init=f"""
            if (usePmeQueue || !usePosqCharges || useCpuPme || doLJPME || deviceIsCpu ||
                cc.getUseMixedPrecision() || cc.getUseDoublePrecision() ||
                !useFixedPointChargeSpreading || cc.getNumContexts()!=1 ||
                force.getNumParticleParameterOffsets() || force.getNumExceptionParameterOffsets() ||
                numParticles!=8867 || !getenv("BCC_GREEN") || fabs(totalCharge)>0.0001)
                throw OpenMMException("Only fixed single-GPU Villin is supported");
            gridSizeX={x}; gridSizeY={y}; gridSizeZ={z};
            ewaldSelfEnergy={float(m.self_energy):.17g};
            cerr<<"BCC {arm} {x} {y} {z} {m.rc} "<<ewaldSelfEnergy<<endl;
            pmeDefines["NUM_ATOMS"]=cc.intToString(numParticles);
            pmeDefines["PADDED_NUM_ATOMS"]=cc.intToString(cc.getPaddedNumAtoms());
            int N=gridSizeX*gridSizeY*gridSizeZ;
            pmeGrid1.initialize<mm_float2>(cc,N,"bccReal");
            pmeGrid2.initialize<mm_float2>(cc,2*N,"bccWork");
            cc.addAutoclearBuffer(pmeGrid2);
            vector<mm_float4> table({green.size//4});
            ifstream file(getenv("BCC_GREEN"),ios::binary);
            if (!file.read((char*)table.data(),sizeof(mm_float4)*table.size()) || file.peek()!=EOF)
                throw OpenMMException("BCC coefficient file mismatch");
            pmeBsplineModuliX.initialize<mm_float4>(cc,table.size(),"bccGreen");
            pmeBsplineModuliX.upload(table);
            fft=cc.createFFT(gridSizeX,gridSizeY,gridSizeZ,false);
        }}
    }}

"""
    s=block(s,'            const int PmeOrder = getenv("V14_ORDER")','    // Add code to subtract off the reciprocal',init)
    cl=''.join(f'#define N{c} {n}\n#define L{c} {v:.8f}f\n' for c,n,v in zip('XYZ',m.n,L))
    cl+=(HERE/'si4/si4.cl').read_text()+'\n'+(HERE/'mix.cl').read_text()
    setup='''
            if (getenv("BCC_SINGLE_WORD")) pmeDefines["BCC_SINGLE_WORD"]="1";
            ComputeProgram program = cc.compileProgram(R"bccgpu(
'''+cl+'''
)bccgpu", pmeDefines);
            pmeSpreadChargeKernel=program->createKernel("bccSpread");
            pmeSpreadChargeKernel->addArg(cc.getPosq());
            pmeSpreadChargeKernel->addArg(pmeGrid2);
            pmeFinishSpreadChargeKernel=program->createKernel("bccFinish");
            pmeFinishSpreadChargeKernel->addArg(pmeGrid2);
            pmeFinishSpreadChargeKernel->addArg(pmeGrid1);
            pmeConvolutionKernel=program->createKernel("bccMix");
            pmeConvolutionKernel->addArg(pmeGrid2);
            pmeConvolutionKernel->addArg(pmeBsplineModuliX);
            pmeConvolutionKernel->addArg(cc.getEnergyBuffer());
            pmeConvolutionKernel->addArg();
            pmeInterpolateForceKernel=program->createKernel("bccGather");
            pmeInterpolateForceKernel->addArg(cc.getPosq());
            pmeInterpolateForceKernel->addArg(cc.getLongForceBuffer());
            pmeInterpolateForceKernel->addArg(pmeGrid1);
        }
    }

'''
    s=block(s,'            // Create kernels for Coulomb PME.', '    // Update particle and exception parameters.',setup)
    execution='''
        Vec3 a,b,c;
        cc.getPeriodicBoxVectors(a,b,c);
        if (fabs(a[0]-4.9163)+fabs(b[1]-4.5981)+fabs(c[2]-3.8869)+fabs(b[0])+fabs(c[0])+fabs(c[1])>1e-6)
            throw OpenMMException("BCC fixed box changed");
        pmeSpreadChargeKernel->execute(cc.getNumAtoms()*8,64);
        pmeFinishSpreadChargeKernel->execute(gridSizeX*gridSizeY*gridSizeZ,64);
        fft->execFFT(pmeGrid1,pmeGrid2,true);
        pmeConvolutionKernel->setArg(3,(int)includeEnergy);
        pmeConvolutionKernel->execute(cc.getEnergyBuffer().getSize(),64);
        fft->execFFT(pmeGrid2,pmeGrid1,false);
        pmeInterpolateForceKernel->execute(cc.getNumAtoms(),64);
    }
'''
    s=block(s,'        if (usePmeQueue)\n            cc.setCurrentQueue(pmeQueue);',
            '    if (dispersionCoefficient != 0.0 && includeDirect)',execution)
    (dest/'Mesh.cpp').write_text('#include <fstream>\n'+s)

if __name__=='__main__':
    generate(sys.argv[1])
