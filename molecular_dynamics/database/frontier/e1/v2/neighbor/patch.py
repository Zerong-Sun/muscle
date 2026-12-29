"""Generate the two N02 translation units inside a fresh v1/build workspace."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
src = Path("gen/ScaledNB.cpp").read_text()
# OpenMM normally skips neighbor lists at <=3000 atoms. Enable the same
# neighbor-list pipeline for all three arms of the 2685-atom water case.
gate = "this->useNeighborList |= ((useNeighborList || deviceIsCpu) && useCutoff);"
assert src.count(gate) == 1
src = src.replace(gate, "this->useNeighborList |= ((useNeighborList || deviceIsCpu || context.getNumAtoms()==2685) && useCutoff);")
control = """if (getenv("MOTION")) defines["MOTION"]="1";"""
assert src.count(control) == 1
src = src.replace(control, control + """
            if (!getenv("E1_NB") || !getenv("MOTION") || !getenv("LOCAL_RANK") ||
                !getenv("V13_BOUNDS") || string(getenv("V13_BOUNDS"))!="normal" ||
                getenv("TIER") || getenv("HALVES") || getenv("V13_TAG") ||
                (context.getNumAtoms()!=8867 && context.getNumAtoms()!=2685))
                throw OpenMMException("N02 requires the fixed water or Villin system");
            const string arm(getenv("E1_NB"));
            if (arm=="class") defines["N02_CLASS"]="1";
            else if (arm=="speed") defines["N02_SPEED"]="1";
            else if (arm!="base") throw OpenMMException("Unrecognized N02 arm");
            fprintf(stderr, "N02,%s,%d\\n", arm.c_str(), context.getNumAtoms());""")
radius = "real radius = v.w > 0.5f ? Q_H : Q_M;"
assert src.count(radius) == 1
# Each sphere holds its current atom. The coarse shell is 0.20 nm, so the
# maximum radius plus shift of each endpoint must be strictly below 0.10 nm.
src = src.replace(radius, radius + """
#if defined(N02_CLASS) || defined(N02_SPEED)
    const int noLJ = (p.w == 0.417f || p.w == 0.4275f || p.w == 0.4102f);
#ifdef N02_CLASS
    radius = noLJ ? 0.053f : radius;
#else
    shift = 0.006f*v.xyz;
    const real slack = noLJ ? 0.028f : (v.w > 0.5f ? 0.038f : 0.008f);
    radius = fmin(0.064f, slack + 1.15f*sqrt(dot(shift,shift)));
#endif
#endif""")
check = (ROOT / "gpu/src/check_list.inc").read_text()
check = check.replace("iteration==101 || iteration==250", "iteration==49 || iteration==79")
marker = "downloadCountEvent.wait();"
assert src.count(marker) == 1
src = src.replace(marker, marker + '\n        if (getenv("N02_AUDIT"))\n' + check)
marker = "    forceRebuildNeighborList = false;"
assert src.count(marker) == 1
src = src.replace(marker, '    if (getenv("N02_AUDIT")) fprintf(stderr,"Q,%d\\n", '
                          'int(forceRebuildNeighborList));\n' + marker)
Path("gen/N02.cpp").write_text(src)

# OpenMM's built-in OpenCL event trace includes the neighbor and direct kernels.
# Record raw start/end ticks, avoiding its assumed nanosecond conversion.
probe = Path("gen/OpenCLContext.cpp").read_text()
probe = probe.replace("//#define ENABLE_PROFILING", "#define ENABLE_PROFILING")
a = probe.index("        if (profileStartTime == 0)")
b = probe.index("    }\n    profilingEvents.clear();", a)
probe = probe[:a] + """        fprintf(stderr, "K,%s,%llu,%llu\\n", profilingKernelNames[i].c_str(),
                (unsigned long long)start, (unsigned long long)end);
""" + probe[b:]
Path("gen/N02Probe.cpp").write_text(probe)
