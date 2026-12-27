"""Construct a diagnostic kernel: only the screening factors use FP64 functions."""
from pathlib import Path
s=Path('combo.h').read_text()
code='''
static inline fvec4 referenceFactor(fvec4 d, float beta, bool force) {
    float out[4];
    for(int i=0;i<4;i++){
        const double z=double(beta)*std::sqrt(double(d[i]));
        out[i]=float(std::erfc(z)+(force ? (2/std::sqrt(std::acos(-1.0)))*z*std::exp(-z*z) : 0.0));
    }
    return fvec4(out);
}
'''
s=s.replace('enum BlockType',code+'enum BlockType')
s=s.replace('approximateFunctionFromTable(ewaldScaleTable, r, FVEC(ewaldDXInv))','referenceFactor(r2,alphaEwald,true)')
s=s.replace('approximateFunctionFromTable(erfcTable, alphaEwald*r, FVEC(erfcDXInv))','referenceFactor(r2,alphaEwald,false)')
Path('ref.h').write_text(s)
