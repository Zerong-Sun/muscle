"""Single precision drift experiments on the fixed Villin OpenCL path."""
import re

OPTIONS = {
    'raw': {'CENTER': None},
    'torque': {'MD_TORQUE': '1'},
    'quotient': {'RESIDUAL': '1'},
    'impulse': {'MD_IMPULSE': '1'},
    'both': {'MD_TORQUE': '1', 'MD_IMPULSE': '1'},
    'register': {'MD_TORQUE': '1', 'MD_REG': '1'},
    'joined': {'MD_TORQUE': '1', 'MD_IMPULSE': '1', 'MD_JOIN': '1'},
    'compact': {'MD_TORQUE': '1', 'MD_REG': '1', 'MD_JOIN': '1'},
    'kahan': {'MD_KAHAN': '1'},
}


def select(source, key, default):
    return f'getenv("{key}") ? string(R"mmcode({source})mmcode") : '+default


def impulse(source, line):
    # Restore v* exactly for free atoms. Reproduce the stored, rounded v*dt
    # before subtracting, otherwise a fused operation would change the residual.
    return source.replace(line, '''            volatile mixed3 freeDelta = velocity.xyz*stepSize.y;
            mixed3 kick = delta.xyz-freeDelta;
            velocity.xyz = fma(kick,(mixed3)(oneOverDt),velocity.xyz);''')


def torque(source):
    # For equal H masses, coefficients of the opposite OH direction must
    # be equal. Remove out-of-plane and antisymmetric impulse components.
    key = 'posDelta[atoms.x] = xp0;'
    assert source.count(key) == 1
    return source.replace(key, '''mixed3 u=apos1.xyz-apos0.xyz, v=apos2.xyz-apos0.xyz;
        mixed3 n=cross(u,v);
        mixed invNorm=1.0f/dot(n,n);
        mixed3 dualU=cross(v,n)*invNorm, dualV=cross(n,u)*invNorm;
        mixed3 h1=xp1.xyz-old1, h2=xp2.xyz-old2;
        mixed coupling=0.5f*(dot(h1,dualV)+dot(h2,dualU));
        mixed3 d1=dot(h1,dualU)*u+coupling*v;
        mixed3 d2=dot(h2,dualV)*v+coupling*u;
        xp1.xyz=old1+d1;
        xp2.xyz=old2+d2;
        xp0.xyz=old0-(m1*d1+m2*d2)*velm[atoms.x].w;
        '''+key)


def compensated(source):
    """Kahan summation for both ends of symmetric pairs within one tile."""
    source = source.replace('__local AtomData localData', '''__local real3 err[FORCE_WORK_GROUP_SIZE];
    __local AtomData localData''')
    source = source.replace('real4 force = 0;', 'real4 force = 0; real3 carry = 0;')
    key = 'localData[localAtomIndex].fx = 0;'
    source = source.replace(key, key+' err[localAtomIndex] = 0;')
    step = '''real3 y1 = -delta.xyz-carry;
                        real3 t1 = force.xyz+y1;
                        carry = (t1-force.xyz)-y1;
                        force.xyz = t1;'''
    source = source.replace('force.xyz -= delta.xyz*dEdR;', 'delta.xyz *= dEdR; '+step)
    source, count = re.subn(r'force.xyz -= delta.xyz;\s+localData\[tbx\+tj\].fx \+= delta.x;\s+'
                            r'localData\[tbx\+tj\].fy \+= delta.y;\s+localData\[tbx\+tj\].fz \+= delta.z;',
                            step+'''
                        int slot = tbx+tj;
                        real3 prev = (real3)(localData[slot].fx,localData[slot].fy,localData[slot].fz);
                        real3 y2 = delta.xyz-err[slot];
                        real3 t2 = prev+y2;
                        err[slot] = (t2-prev)-y2;
                        localData[slot].fx = t2.x;
                        localData[slot].fy = t2.y;
                        localData[slot].fz = t2.z;''', source)
    assert count == 3 and source.count('real3 t1 =') == 4
    return source
