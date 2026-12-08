"""Partition independent hypotheses; preserve the serial evidence and fold order."""
import os
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
import numpy as np

_STATE=None

def _initialize(rt,scans,mode,ppm,method,profile):
    global _STATE
    _STATE=(rt,scans,mode,ppm,method,profile)

def _worker(item):
    from .near_mass_filter import _assess_serial
    indices,records=item
    return indices,_assess_serial(records,*_STATE)

def partitions(records,ppm):
    from .near_mass_filter import PROTON,C13
    # Joining all appearances of a code retains every independent-charge and
    # plan-propagation witness. Ignoring RT here only merges extra work; it
    # cannot separate a pair considered by the serial coelution rule.
    zs=np.array([int(r['charge']) for r in records])
    targets=np.array([float(r['theoretical_mz']) for r in records])
    neutral=zs*(targets-PROTON)
    rows=sorted(set((str(r['code']),float(m)) for r,m in zip(records,neutral)))
    codes=sorted({c for c,m in rows});parent={c:c for c in codes}
    def root(c):
        while parent[c]!=c:parent[c]=parent[parent[c]];c=parent[c]
        return c
    order=np.argsort([m for c,m in rows],kind='stable')
    rows=[rows[i] for i in order];masses=np.array([m for c,m in rows])
    for code,mass in rows:
        tolerance=max(.04,4*mass*ppm*1e-6)
        for shift in (0,1,2):
            center=mass-shift*C13
            lo=masses.searchsorted(center-tolerance,'left');hi=masses.searchsorted(center+tolerance,'right')
            for other,_ in rows[lo:hi]:
                a,b=root(code),root(other)
                if a!=b:parent[b]=a
    components={}
    for i,row in enumerate(records):components.setdefault(root(str(row['code'])),[]).append(i)
    return list(components.values())

def assess_parallel(records,rt,scans,mode,ppm,method,profile):
    from .near_mass_filter import _assess_serial
    requested=int(os.environ.get('GE_NEAR_MASS_WORKERS','4'))
    scan_bytes=sum(mz.nbytes+y.nbytes for _,mz,y in scans)
    workers=min(max(1,requested),os.cpu_count() or 1,max(1,(512*1024*1024)//max(1,scan_bytes)))
    if workers<2 or len(records)<500 or multiprocessing.current_process().daemon:
        return _assess_serial(records,rt,scans,mode,ppm,method,profile)
    components=partitions(records,ppm)
    if len(components)<2:return _assess_serial(records,rt,scans,mode,ppm,method,profile)
    workers=min(workers,len(components));bins=[[] for _ in range(workers)];loads=[0]*workers
    for component in sorted(components,key=lambda group:(-len(group),group[0])):
        k=min(range(workers),key=lambda k:loads[k]);bins[k].extend(component);loads[k]+=len(component)**2
    items=[]
    for indices in bins:
        indices.sort();items.append((indices,[records[i] for i in indices]))
    result=[None]*len(records);groups=[]
    # Spawn works in the Windows Python worker as well as the validation host.
    # Keep task completion separate from the deterministic global-index fold.
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn'),
                             initializer=_initialize,initargs=(rt,scans,mode,ppm,method,profile)) as pool:
        for indices,evidence in pool.map(_worker,items):
            local_groups={}
            for index,row in zip(indices,evidence):
                result[index]=row
                if row['near_mass_group']:local_groups.setdefault(row['near_mass_group'],[]).append(index)
            groups.extend(local_groups.values())
    for rank,members in enumerate(sorted(groups,key=min),1):
        name=f'NM{rank:06d}'
        for index in members:result[index]['near_mass_group']=name
    print(f'NEAR_MASS_PARALLEL workers={workers} components={len(components)} candidates={len(records)}',flush=True)
    return result
