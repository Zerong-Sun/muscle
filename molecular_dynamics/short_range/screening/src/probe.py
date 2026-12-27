"""Split the previous mask-to-branch contrast, recording a trace only in the counter version."""
from pathlib import Path
base=Path(__file__).resolve().parents[2]/'src'
p=Path('stage.h')
s=p.read_text()
s=s.replace('S==9 || S==12 || S==19','S==9 || S==12 || S==19 || S>=22')
pin='if constexpr(S==18) {'
assert s.count(pin)==1
s=s.replace(pin,'''if constexpr(S==8) {
             const int bits=(include[0]!=0) + 2*(include[1]!=0) + 4*(include[2]!=0) + 8*(include[3]!=0);
             stream[blockIndex].push_back(bits);
        }
        if constexpr(S==20 || S==23) { int b=any(include); asm volatile(""::"r"(b)); continue; }
        if constexpr(S==21 || S==24) { int b=any(include); if(b) asm volatile(""::"r"(b)); continue; }
        if constexpr(S==18 || S==22) {''')
p.write_text(s)
s=(base/'kernel.cpp').read_text().replace('static vector<Count> stats;', 'static vector<Count> stats; static vector<vector<unsigned char>> stream;')
s=s.replace('stats.resize(list.getNumBlocks());','stats.resize(list.getNumBlocks()); stream.resize(list.getNumBlocks());')
s=s.replace('MAKE(19);','MAKE(19); MAKE(20); MAKE(21); MAKE(22); MAKE(23); MAKE(24);')
s=s.replace('"indexed_geometry"}','"indexed_geometry","any","branch_bit","indexed_mask","indexed_any","indexed_branch_bit"}')
s=s.replace('0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19','2,18,19,20,21,22,23,24')
s=s.replace('    counters.close();','''    counters.close();
    ofstream bits("screen.bits",ios::binary);
    for(const auto& v:stream) bits.write((const char*)v.data(),v.size());
    bits.close();''')
assert 'MAKE(24)' in s
Path('screen.cpp').write_text(s)
