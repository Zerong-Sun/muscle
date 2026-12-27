"""Patch ordered's private, fixed-box CPU source tree. The integer keys are always positive."""
from pathlib import Path
def sub(file,a,b):
    p=Path(file)
    s=p.read_text()
    assert s.count(a)==1,a
    p.write_text(s.replace(a,b))
h='include/CpuNeighborList.h'
sub(h,'    bool isDense() const', '''    struct alignas(64) View {
        std::vector<int> list;
        int bin=-1;
        size_t used=0;
    };
    mutable std::vector<View> views;
    std::vector<double> motion2;
    double maxMotion=0;
    bool isDense() const''')
k='src/CpuKernels.cpp'
sub(k,'        double padding = data.paddedCutoff-data.cutoff;;','''        auto& table=*data.neighborList;
        table.motion2.resize(numParticles);
        double max2=0;
        double padding = data.paddedCutoff-data.cutoff;''')
sub(k,'            if (dist2 > closeCutoff2) {','''            table.motion2[i]=dist2;
            max2=max(max2,dist2);
            if (dist2 > closeCutoff2) {''')
sub(k,'            lastPositions = posData;','''            lastPositions = posData;
            fill(table.motion2.begin(),table.motion2.end(),0.0);
            max2=0;''')
sub(k,'\n    }\n}\n\ndouble CpuCalcForcesAndEnergyKernel::finishComputation','''
        table.maxMotion=sqrt(max2);
    }
}

double CpuCalcForcesAndEnergyKernel::finishComputation''')
p='src/CpuNeighborList.cpp'
sub(p,'    dense = false;', '''    if (numAtoms>65535 || periodicBoxVectors[1][0]!=0 || periodicBoxVectors[2][0]!=0 ||
        periodicBoxVectors[2][1]!=0 || maxDistance!=1.25f)
        throw OpenMMException("geometry probe requires <=65535 particles and a fixed orthogonal 1.25 nm list");
    views.resize((numAtoms+3)/4);
    dense = false;''')
sub(p,'        const size_t count = ids.size();','''        views[i].bin=-1;
        const fvec4 ax(blockAtomX.data()),ay(blockAtomY.data()),az(blockAtomZ.data());
        const float lx=periodicBoxVectors[0][0],ly=periodicBoxVectors[1][1],lz=periodicBoxVectors[2][2];
        const float rx=1/lx,ry=1/ly,rz=1/lz;
        const size_t count = ids.size();''')
sub(p,'            keys[k]=(j<<4) | (mask&15);','''            const float* r=atomLocations+4*j;
            auto x=ax-r[0],y=ay-r[1],z=az-r[2];
            x-=round(x*rx)*lx;
            y-=round(y*ry)*ly;
            z-=round(z*rz)*lz;
            // Include even excluded lanes. They can only make this lower bound smaller.
            const float m2=vminvq_f32(x*x+y*y+z*z);
            const int code=std::min(2047,int(512.0f*m2));
            keys[k]=(code<<20) | (j<<4) | (mask&15);''')
