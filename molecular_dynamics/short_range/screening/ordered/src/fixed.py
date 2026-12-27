"""Make direct force and exclusion scheduling independent of worker completion times."""
from pathlib import Path
p=Path('src/CpuNonbondedForce.cpp')
s=p.read_text()
a=s.index('        while (true) {',s.index('void CpuNonbondedForce::threadComputeDirect'))
b=s.index('            calculateBlockEwaldIxn',a)
s=s[:a]+'''        for (int nextBlock=threadIndex; nextBlock<neighborList->getNumBlocks(); nextBlock+=numThreads) {
'''+s[b:]
a=s.index('        while (true) {',a)
b=s.index('            int end =',a)
s=s[:a]+'''        for (int start=threadIndex*groupSize; start<numberOfAtoms; start+=groupSize*numThreads) {
'''+s[b:]
assert s.count('int nextBlock = atomicCounter++')==1
p.write_text(s)
