"""V12. Test the low parts separately in force kernels and the SHAKE solve."""
from origin import once, VARIANTS

MODES = {
    'refit': dict(MD_POLISH='1'),
    'smooth': dict(MD_SYNC='1',MD_POLISH='1'),
    'close': dict(MD_SYNC='1',MD_POLISH_TIGHT='1'),
    'sync': dict(MD_SYNC='1'),
    'synctight': dict(MD_SYNC='1',MD_TIGHT='1'),
    'tight': dict(MD_TIGHT='1'),
    'local': dict(MD_LOCAL='1'),
    'realspace': dict(MD_DIRECT='1'),
    'mesh': dict(MD_MESH='1'),
    'allforce': dict(MD_LOCAL='1',MD_DIRECT='1',MD_MESH='1'),
}
OPTIONS = {k: {**VARIANTS['bond100'],**v} for k,v in MODES.items()}


def constraints(source):
    # Only in the disjoint SHAKE branch of the joined position kernel.
    start = source.index('if (index >= numClusters) {')
    end = source.index('            continue;',start)
    body = source[start:end]
    assert body.count('d2*tol)')==3
    return source[:start]+body.replace('d2*tol)','d2*1.0e-7f)')+source[end:]


def observe(source):
    """Opt-in diagnostic I/O. Ordinary uploads still clear the low parts."""
    key='    cc.getThreadPool().waitForThreads();\n}'
    start=source.index('void CommonUpdateStateDataKernel::getPositions')
    end=source.index('void CommonUpdateStateDataKernel::setPositions',start)
    read=once(source[start:end],key,'''    cc.getThreadPool().waitForThreads();
    if (getenv("MD_CARRY") && getenv("MD_REPORT")) {
        vector<mm_float4> low;
        cc.getPosqCorrection().download(low);
        for (int i=0; i<numParticles; i++)
            positions[i] += Vec3(low[i].x,low[i].y,low[i].z);
    }
}''')
    source=source[:start]+read+source[end:]
    key='    if (getenv("MD_CARRY"))\n        cc.clearBuffer(cc.getPosqCorrection());'
    return once(source,key,'''    if (getenv("MD_CARRY") && getenv("MD_UPLOAD")) {
        vector<mm_float4> low(cc.getPaddedNumAtoms(), mm_float4(0,0,0,0));
        for (int i=0; i<numParticles; i++) {
            const Vec3& p=positions[i];
            low[i]=mm_float4(p[0]-(float)p[0],p[1]-(float)p[1],p[2]-(float)p[2],0);
        }
        cc.getPosqCorrection().upload(low);
    }
    else if (getenv("MD_CARRY"))
        cc.clearBuffer(cc.getPosqCorrection());''')


def bonded(source):
    """All pair differences in BondedUtilities including PME exclusions."""
    key='    s<<") {\\n";'
    source=once(source,key,'''    if (getenv("MD_LOCAL"))
        s<<", GLOBAL const real4* RESTRICT low, GLOBAL const int* RESTRICT atomOrder";
'''+key)
    key='    s<<computeForce<<"\\n";'
    source=once(source,key,'''    if (getenv("MD_LOCAL")) {
        map<string,string> code;
        for (int i=1; i<=numAtoms; ++i)
            for (int j=1; j<=numAtoms; ++j) if (i!=j) {
                string a=context.intToString(i), b=context.intToString(j);
                string match="make_real3(pos"+a+".x-pos"+b+".x, pos"+a+".y-pos"+b+".y, pos"+a+".z-pos"+b+".z)";
                code[match]="((pos"+a+".xyz-pos"+b+".xyz)+(low[atomOrder[atom"+a+"]].xyz-low[atomOrder[atom"+b+"]].xyz))";
            }
        s<<context.replaceStrings(computeForce,code)<<"\\n";
    }
    else
        '''+key.strip())
    key='            kernel->addArg(context.getEnergyParamDerivBuffer());'
    return once(source,key,key+'''
        if (getenv("MD_LOCAL")) {
            kernel->addArg(context.getPosqCorrection());
            kernel->addArg(context.getAtomIndexArray());
        }''')


def direct(nb,kernel):
    """Carry low components through each local-memory tile, including exclusions."""
    kernel=once(kernel,'PARAMETER_ARGUMENTS)', '''PARAMETER_ARGUMENTS, __global const real4* restrict low,
        __global const int* restrict atomOrder)''')
    kernel=once(kernel,'__local AtomData localData','''__local real3 low2[FORCE_WORK_GROUP_SIZE];
    __local AtomData localData''')
    for key,var in [('LOAD_ATOM1_PARAMETERS','real3 low1 = atom1 < NUM_ATOMS ? low[atomOrder[atom1]].xyz : (real3)(0);'),
                    ('LOAD_LOCAL_PARAMETERS_FROM_1','low2[localAtomIndex] = low1;'),
                    ('LOAD_LOCAL_PARAMETERS_FROM_GLOBAL','low2[localAtomIndex] = j < NUM_ATOMS ? low[atomOrder[j]].xyz : (real3)(0);'),
                    ('CLEAR_LOCAL_PARAMETERS','low2[localAtomIndex] = 0;')]:
        kernel=kernel.replace(key,key+'\n                '+var)
    key='real r2 = delta.x*delta.x'
    assert kernel.count(key)==4
    kernel=kernel.replace(key,'delta.xyz += low2[atom2]-low1;\n                '+key)
    key='string impl = kernelSource;'
    nb=once(nb,key,key+'\n    if (getenv("MD_DIRECT")) impl=R"mmcode('+kernel+')mmcode";')
    key='kernel.setArg<cl::Memory>(index++, context.getEnergyParamDerivBuffer().getDeviceBuffer());'
    return once(nb,key,key+'''
    if (getenv("MD_DIRECT")) {
        kernel.setArg<cl::Buffer>(index++, context.getPosqCorrection().getDeviceBuffer());
        kernel.setArg<cl::Buffer>(index++, context.getAtomIndexArray().getDeviceBuffer());
    }''')


def mesh(calc,pme):
    """Perturb the continuous grid coordinate, before extracting integer and fraction."""
    for name in ('gridSpreadCharge','gridInterpolateForce'):
        start=pme.index('KERNEL void '+name+'(')
        end=pme.index('int3 gridIndex =',start)
        piece=pme[start:end]
        p=piece.index(') {')
        piece=piece[:p]+', GLOBAL const real4* RESTRICT low, GLOBAL const int* RESTRICT atomOrder'+piece[p:]
        # Rectangular Villin cell only. Wrap when the extra fraction crosses a grid boundary.
        size='(real3)(GRID_SIZE_X, GRID_SIZE_Y, GRID_SIZE_Z)'
        piece+='''real3 sizes = '''+size+''';
        t = fma(low[atomOrder[atom]].xyz, sizes*(real3)(recipBoxVecX.x,recipBoxVecY.y,recipBoxVecZ.z), t);
        t = select(t,t+sizes,t < (real3)(0));
        t = select(t,t-sizes,t >= sizes);
        '''
        pme=pme[:start]+piece+pme[end:]
    for kernel in ('pmeSpreadChargeKernel','pmeInterpolateForceKernel'):
        key=kernel+'->addArg(charges);'
        calc=once(calc,key,key+f'''
            if (getenv("MD_MESH")) {{
                {kernel}->addArg(cc.getPosqCorrection());
                {kernel}->addArg(cc.getAtomIndexArray());
            }}''')
    return once(calc,'cc.replaceStrings(CommonKernelSources::pme, replacements)',
                'cc.replaceStrings(getenv("MD_MESH") ? string(R"mmcode('+pme+')mmcode") : CommonKernelSources::pme, replacements)')


def sync(registered):
    """Move using the final half velocity. Keep both addition and product residuals."""
    start=registered.index('            int logical = atomIndex[index];')
    end=registered.index('#ifdef SUPPORTS_DOUBLE_PRECISION',start)
    source=registered[:start]+registered[end:]
    key='velocity.xyz = fma(kick,(mixed3)(oneOverDt),velocity.xyz);'
    return once(source,key,key+'''
            int logical = atomIndex[index];
            real3 carry = debt[logical].xyz;
            real3 y = fma(velocity.xyz,(real3)(stepSize.y),carry);
            real3 next = pos.xyz+y;
            real3 tail = fma(velocity.xyz,(real3)(stepSize.y),-y)+carry;
            debt[logical] = (real4)((y-(next-pos.xyz))+tail,0.0f);
            pos.xyz = next;''')


def polish(kernel):
    """One linearized constraint residual solve, symmetric H masses and fixed TIP3P."""
    # Invert the ideal three-edge Gram matrix in symmetric/antisymmetric coordinates.
    # A=(1+k)*L^2, B=k*(L^2-H^2/2), C=H^2/2, D=2*H^2.
    k,L,H=1.008/16,0.09572,0.15139006545273223
    A,B,C,D=(1+k)*L**2,k*(L**2-H**2/2),H**2/2,2*H**2
    P=1/(A+B)
    Q=1/(D-2*C*C*P)
    key='xp1.xyz=old1+d1;'
    return once(kernel,key,f'''mixed3 d0=-(m1*d1+m2*d2)*velm[atoms.x].w;
        mixed3 p=u+((old1.xyz-old0.xyz)+(d1-d0));
        mixed3 q=v+((old2.xyz-old0.xyz)+(d2-d0));
        mixed3 w=q-p;
        mixed b1=0.5f*fma(params.x,params.x,-dot(p,p));
        mixed b2=0.5f*fma(params.x,params.x,-dot(q,q));
        mixed b3=0.5f*fma(params.y,params.y,-dot(w,w));
        mixed g=(b3-{C*P:.10e}f*(b1+b2))*{Q:.10e}f;
        mixed sum=(b1+b2-{2*C:.10e}f*g)*{P:.10e}f;
        mixed diff=(b1-b2)*{1/(A-B):.10e}f;
        mixed3 crossTerm=g*(v-u);
        d1+=0.5f*(sum+diff)*u-crossTerm;
        d2+=0.5f*(sum-diff)*v+crossTerm;
        '''+key)
