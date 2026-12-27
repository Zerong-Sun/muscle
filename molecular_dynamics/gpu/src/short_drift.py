from bench import run
import numpy as np,csv
with open('sensitivity.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['variant','seed','ps','slope_kJ_mol_ns','residual_RMS_kJ_mol','delta_kJ_mol'])
    for v in ['stock','residual','center','center-residual','wg128-narrow-dual','wg128-narrow-dual-center-residual']:
        tag='pilot_'+v
        run(v,tag,25000)
        t,y=np.loadtxt(tag+'.csv',delimiter=',',skiprows=1,usecols=(1,4),unpack=True)
        x=t/1000
        line=np.polyfit(x,y,1)
        vals=[v,101,50,line[0],np.std(y-np.polyval(line,x)),y[-1]-y[0]]
        print(*vals,flush=True)
        w.writerow(vals)
        f.flush()
