"""Specialize a private rect build for the loop/workgroup/precision sweep."""
import shutil
from pathlib import Path

def replace(text, old, new):
    assert text.count(old)==1,old
    return text.replace(old,new)

src=Path('rect/Mesh.cpp').read_text()
i=src.index('KERNEL void bccGather(')
src=src[:i]+src[i:].replace('#pragma unroll','#pragma unroll 1',1)
src=replace(src,'if (getenv("BCC_SINGLE_WORD"))', '''pmeDefines["BCC_WG"]=getenv("G2_WG")?getenv("G2_WG"):"64";
            if (getenv("BCC_SINGLE_WORD"))''')
# 28 fractional bits give +/- 8 e. For fixed geometry only; see node bound.
src=src.replace('0x1p26f','0x1p28f').replace('0x1p-26f','0x1p-28f').replace('26 fractional bits','28 fractional bits').replace('32 e.','8 e.')
src=replace(src,'pmeSpreadChargeKernel->execute(cc.getNumAtoms()*8,64);','''const int wg=atoi(pmeDefines.at("BCC_WG").c_str());
        pmeSpreadChargeKernel->execute(cc.getNumAtoms()*8,wg);''')
src=replace(src,'pmeInterpolateForceKernel->execute(cc.getNumAtoms(),64);','pmeInterpolateForceKernel->execute(cc.getNumAtoms(),wg);')
Path('testg').mkdir(exist_ok=True)
Path('testg/TestMesh.cpp').write_text(src)
shutil.copyfile('rect/green.bin','testg/green.bin')
