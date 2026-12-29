"""Elongated tiles and sign-bounded sparse global deposits."""
from deposit import once, between, Path
s=Path('gen/Deposit.cpp').read_text()
s=once(s,'mode<0 || mode>3 || tx<4 || ty<4 || tz<4 || tx>8 || ty>10 || tz>10',
       'mode<4 || mode>8 || tx<2 || ty<2 || tz<4 || tx>14 || ty>10 || tz>36')
s=once(s,'block>512','block>256')
s=once(s,'pmeDefines["V16_MODE"]=cc.intToString(mode);','''int npos=0, nneg=0;
            for (auto q : baseParticleParamVec) {
                if (q.x>0) npos++;
                if (q.x<0) nneg++;
            }
            if (npos>8192 || nneg>8192) throw OpenMMException("V16 signed bound exceeded");
            cerr<<"SIGN16 "<<npos<<" "<<nneg<<endl;
            pmeDefines["V16_MODE"]=mode==4 ? "0" : mode==5 ? "1" : "2";
            if (mode!=6) pmeDefines["WIDE_LOW"]="1";
            if (mode==8) pmeDefines["DENSE_LOCAL"]="1";''')
key='real x = add*32768.0f;'
assert s.count(key)==2
s=s.replace(key,'''#ifdef WIDE_LOW
                    real x = add*16384.0f;
                    int high = convert_int_rtz(x);
                    int low = convert_int_rtz((x-(real)high)*262144.0f);
#else
                    '''+key)
key='int low = convert_int_rtz((x-(real)high)*131072.0f);'
s=s.replace(key,key+'\n#endif')
key='mm_long v = (mm_long)as_int(words[index+gridSize])*131072L+(mm_long)as_int(words[index]);'
s=once(s,key,'''#ifdef WIDE_LOW
        mm_long v = (mm_long)as_int(words[index+gridSize])*262144L+(mm_long)as_int(words[index]);
#else
        '''+key+'''
#endif''')
key='''                    atomic_add(words+index+G16,(uint)high);
                    HIT16(z);
                    HIT16(w);'''
s=once(s,key,'''                    HIT16(z);
#ifdef WIDE_LOW
                    if (high!=0)
#endif
                    {
                        atomic_add(words+index+G16,(uint)high);
                        HIT16(w);
                    }''')
key='if (fabs(add)>2.3e-10f) {'
s=s.replace(key,'''#if defined(DENSE_LOCAL) && !defined(COUNT16)
                {
#else
                '''+key+'''
#endif''',1)
Path('gen/Flex.cpp').write_text(s)
