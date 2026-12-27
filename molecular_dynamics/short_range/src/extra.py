"""Generate additional compile-time probes after prepare.py, in a separate scratch directory."""
from pathlib import Path
stage=Path('stage.h')
s=stage.read_text().replace('S==9 || S==12 || S==19','S==9 || S==12 || S==19 || S==20 || S==21 || S==22')
s=s.replace('if (!any(include))','''if constexpr(S==20 || S==22) {
            r2=blend(FVEC(1.0f),r2,include);
        }
        else if (!any(include))''')
s=s.replace('gatherVecPair(table.data(), index, s1, s2);','''if constexpr(S==21 || S==22) {
        ivec4 idx=index;
        auto a=vcombine_f32(vld1_f32(table.data()+idx[0]),vld1_f32(table.data()+idx[1]));
        auto b=vcombine_f32(vld1_f32(table.data()+idx[2]),vld1_f32(table.data()+idx[3]));
        s1=FVEC(vuzp1q_f32(a,b)); s2=FVEC(vuzp2q_f32(a,b));
    }
    else gatherVecPair(table.data(), index, s1, s2);''')
assert 'vuzp1q_f32' in s and 'r2=blend' in s
stage.write_text(s)
s=Path(__file__).with_name('kernel.cpp').read_text()
s=s.replace('MAKE(19);','MAKE(19); MAKE(20); MAKE(21); MAKE(22);')
s=s.replace('"indexed_geometry"}','"indexed_geometry","no_skip","narrow","both"}')
s=s.replace('7,8,9,12,14}', '7,8,9,12,14,20,21,22}')
s=s.replace('0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19','7,9,13,20,21,22')
Path('extra.cpp').write_text(s)
