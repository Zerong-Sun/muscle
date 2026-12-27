"""Add a third strategy to patch.py: compile a displacement-controlled prefix of 14 distance bins."""
from pathlib import Path
def edit(file,old,new):
    p=Path(file)
    text=p.read_text()
    assert text.count(old)==1,old
    p.write_text(text.replace(old,new))
h='include/CpuNonbondedForce.h'
edit(h,'            std::vector<unsigned> keys;', '''            std::vector<unsigned> keys;
            std::vector<unsigned> bin[14];
            size_t end[14]={};''')
edit(h,'        bool refresh=false;', '''        bool refresh=false;
        int prefix=0;''')
h='src/CpuNonbondedForce.cpp'
p=Path(h)
t=p.read_text()
start=t.index('    skin=std::getenv')
end=t.index('    threadEnergy.resize',start)
p.write_text(t[:start]+'''    if (!pme || triclinic || !periodic || neighborList->isDense() ||
        neighborList->getBlockSize()!=4 || numberOfAtoms>=(1<<28) ||
        cutoffDistance!=1.0f) throw OpenMMException("shells probe requires 4-wide fixed-box PME and 1 nm cutoff");
    const bool changed=epoch!=neighborList->generation;
    epoch=neighborList->generation;
    inner.resize(neighborList->getNumBlocks());
    refresh=changed || reference.size()!=numberOfAtoms;
    prefix=0;
    if(refresh) reference=atomCoordinates;
    else {
        double a=0,b=0;
        for(int i=0;i<numberOfAtoms;i++){
            const auto d=atomCoordinates[i]-reference[i];
            const double d2=d.dot(d);
            if(d2>a){ b=a; a=d2; } else if(d2>b) b=d2;
        }
        const double reach=sqrt(a)+sqrt(b);
        prefix=min(13,int(ceil((reach+0.00002)*50.0)));
        if (getenv("NB_ALL_BINS")) prefix=13;
    }
'''+t[end:])
h='include/CpuNonbondedForceFvec.h'
edit(h,'size_t n=path==2 ? cache.used : ids.size();', '''size_t n=path==2 ? cache.end[prefix] : ids.size();
        if constexpr(path==1) for(auto& v:cache.bin) v.clear();''')
edit(h,'            const float reach=static_cast<float>(cutoffDistance+skin);','')
edit(h,'''            const auto near=blendZero(safe2<reach*reach,allowed);
            cache.keys[cache.used]=(unsigned(atom)<<4) | unsigned(mask&15);
            cache.used+=any(near);''','''            const FVEC dist2=blend(FVEC(4.0f),safe2,allowed);
            const float nearest=std::sqrt(std::min(std::min(dist2[0],dist2[1]),std::min(dist2[2],dist2[3])));
            const int band=std::min(13,std::max(0,int(std::ceil((nearest-1.0f)*50.0f))));
            cache.bin[band].push_back((unsigned(atom)<<4)|unsigned(mask&15));''')
edit(h,'''    if(skin==0) loop(std::integral_constant<int,0>{});
    else if(refresh) loop(std::integral_constant<int,1>{});
    else loop(std::integral_constant<int,2>{});''','''    if(refresh) {
        loop(std::integral_constant<int,1>{});
        for(int k=0;k<14;k++){
            const auto& v=cache.bin[k];
            std::copy(v.begin(),v.end(),cache.keys.begin()+cache.used);
            cache.used+=v.size();
            cache.end[k]=cache.used;
        }
    }
    else loop(std::integral_constant<int,2>{});''')
