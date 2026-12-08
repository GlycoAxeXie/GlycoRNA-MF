"""Measured near-mass ownership before integration; no scoring/integrator changes.

A lower isotope is evidence only when the parent envelope is actually observed.
Nearby theoretical masses, M-1 presence and intensity ratios alone never reject.
"""
from pathlib import Path
from functools import lru_cache
import csv,json,math
import numpy as np
from .extraction import extract_window
from .rna_isotope_identity import spectral_peak
from scipy.signal import find_peaks

C13=1.00335483507
PROTON=1.007276466621
_AUDIT_PATH=None


def configure_audit(path):
    global _AUDIT_PATH
    _AUDIT_PATH=Path(path) if path else None


@lru_cache(maxsize=1)
def empirical_bounds():
    return json.loads(Path(__file__).with_name('isotope_ratio_bounds.json').read_text(encoding='utf8'))


def ratio_bounds(mode,charge,order,method=None):
    method=method or {}
    if not method.get('near_mass_ratio_auto',True):
        lo=float(method.get('near_mass_ratio_min',0));hi=float(method.get('near_mass_ratio_max',float('inf')))
        if not 0<=lo<hi:raise ValueError('M-1/M lower bound must be below the upper bound')
        return lo,hi
    value=empirical_bounds().get(mode,{}).get(str(int(charge)),{}).get(str(min(2,int(order))))
    # An unmeasured mode/charge is not assigned an invented fixed ratio.
    return (float(value['min']),float(value['max'])) if value else (0.,float('inf'))


def profile_source(path):
    if path is None:return False
    import xml.etree.ElementTree as ET
    from .mzml import _cv
    for _,elem in ET.iterparse(str(path),events=('end',)):
        if elem.tag.endswith('spectrum'):
            level=_cv(elem,'MS:1000511')
            if level is not None and level.attrib.get('value')=='1':return _cv(elem,'MS:1000128') is not None
            elem.clear()
    return False


def _float(row,key,default=0.):
    try:
        value=float(row.get(key,default));return value if math.isfinite(value) else default
    except (TypeError,ValueError):return default


def _assess_serial(records,rt,scans,mode='Glycan',ppm=10.,method=None,profile=False):
    """Return aligned audit records. Never mutate input candidates or spectra."""
    method=method or {};rt=np.asarray(rt,float);n=len(records)
    result=[dict(near_mass_group='',near_mass_parent='',near_mass_excluded=False,
                 near_mass_independent_evidence='',near_mass_reason='no coeluting near-mass competitor',
                 m_minus1_intensity=np.nan,m_intensity=np.nan,m_minus1_ratio=np.nan,
                 m_minus1_nominal_intensity=np.nan,near_mass_parent_ratio=np.nan,
                 near_mass_ratio_min=np.nan,near_mass_ratio_max=np.nan,
                 near_mass_shared_scans=0,near_mass_shape_correlation=np.nan,
                 near_mass_spacing_error=np.nan,near_mass_exclude_ions='[]',
                 near_mass_full_cluster_scans=0,near_mass_shift=0,near_mass_mminus1_ge2=False,
                 near_mass_source_trace='[]',near_mass_fuc_rule='') for _ in records]
    if n<2 or not len(rt):return result
    times=np.array([_float(r,'rt',_float(r,'quant_apex_rt')) for r in records]);zs=np.array([int(r['charge']) for r in records])
    targets=np.array([float(r['theoretical_mz']) for r in records]);masses=zs*(targets-PROTON)
    starts=np.array([_float(r,'peak_start_rt',t) for r,t in zip(records,times)]);ends=np.array([_float(r,'peak_end_rt',t) for r,t in zip(records,times)])
    apex=rt.searchsorted(times);apex=np.clip(apex,0,len(rt)-1);left=np.clip(apex-1,0,len(rt)-1);apex=np.where(abs(rt[left]-times)<=abs(rt[apex]-times),left,apex)
    order=np.argsort(masses,kind='stable');sorted_mass=masses[order];links=[];parents=list(range(n))
    def root(i):
        while parents[i]!=i:parents[i]=parents[parents[i]];i=parents[i]
        return i
    def coelute(i,j):
        lo=max(starts[i],starts[j]);hi=min(ends[i],ends[j]);short=min(ends[i]-starts[i],ends[j]-starts[j])
        # Detection apices and boundaries are hints only. Quantitation searches
        # beyond them; actual same-scan source identity is checked below.
        return short>0 and hi>=lo or abs(times[i]-times[j])<=.7
    # Arrays are needed for grouping above; the scan loops use the same
    # values as native scalars to avoid repeated NumPy scalar dispatch.
    times=times.tolist();zs=zs.tolist();targets=targets.tolist()
    masses=masses.tolist();starts=starts.tolist();ends=ends.tolist();apex=apex.tolist()
    for i in range(n):
        tolerance=max(.04,4*masses[i]*ppm*1e-6)
        for shift in (0,1,2):
            center=masses[i]-shift*C13
            lo=sorted_mass.searchsorted(center-tolerance,'left');hi=sorted_mass.searchsorted(center+tolerance,'right')
            for j in order[lo:hi]:
                j=int(j)
                if j==i or records[i]['code']==records[j]['code'] or not coelute(i,j):continue
                if shift and masses[j]>=masses[i]:continue
                if shift==0 and j>i:continue
                a=root(i);b=root(j)
                if a!=b:parents[max(a,b)]=min(a,b)
                if shift:links.append((i,j,shift))
    members={}
    for i in range(n):members.setdefault(root(i),[]).append(i)
    groups={key:f'NM{rank:06d}' for rank,key in enumerate(sorted(k for k,g in members.items() if len(g)>1),1)}
    empty_peak=dict(present=False,mz=np.nan,height=0.,prominence_fraction=0.,apices=(),source_apices=(),source_index=None)
    @lru_cache(maxsize=None)
    def measured(index,target):
        _,mz,y=scans[index]
        radius=max(.05,target*ppm*6e-6);a,b=mz.searchsorted([target-radius,target+radius])
        if a==b:
            # The inspected radius encloses the inclusive extraction window.
            # Keep validation behavior even for an empty native spectrum.
            if not np.isfinite(target) or target<=0 or not np.isfinite(ppm) or ppm<=0:
                extract_window(mz,y,target,ppm)
            return 0.0,float('nan'),empty_peak
        signal,centroid=extract_window(mz,y,target,ppm)
        x=np.asarray(mz[a:b]);v=np.asarray(y[a:b])
        ids=find_peaks(v)[0] if profile else np.arange(len(x))
        ids=ids[(abs(x[ids]-target)<=target*ppm*1e-6)&(v[ids]>0)]
        if profile:
            peak=spectral_peak(mz,y,target,ppm,profile,min_prominence_fraction=0.)
        elif len(ids):
            j=int(ids[np.argmax(v[ids])])
            peak=dict(present=True,mz=float(x[j]),height=float(v[j]),prominence_fraction=1.)
        else:
            peak=dict(present=False,mz=np.nan,height=0.,prominence_fraction=0.)
        peak['apices']=tuple((float(x[j]),float(v[j])) for j in ids)
        peak['source_apices']=tuple((int(a+j),float(x[j]),float(v[j])) for j in ids)
        peak['source_index']=int(a+ids[np.argmin(abs(x[ids]-peak['mz']))]) if peak['present'] and len(ids) else None
        return signal,centroid,peak
    by_child={}
    for child,parent,order_shift in links:by_child.setdefault(child,[]).append((parent,order_shift))
    competing_cache={}
    def competing_sources(child,k,offset,charge):
        key=(child,k,offset,charge)
        if key not in competing_cache:
            indices=set()
            for parent,order_shift in by_child.get(child,()):
                pm=masses[parent]/charge+PROTON
                indices.update(p[0] for p in measured(k,pm+(order_shift+offset)*C13/charge)[2]['source_apices'])
            competing_cache[key]=indices
        return competing_cache[key]
    for key,g in members.items():
        if key not in groups:continue
        for i in g:
            result[i]['near_mass_group']=groups[key];result[i]['near_mass_reason']='near-mass hypothesis; no demonstrated isotope alias'
            m,_,_=measured(apex[i],targets[i]);minus=measured(apex[i],targets[i]-C13/zs[i])[0] if method.get('m_minus1_enabled',True) else None
            result[i].update(m_intensity=m,m_minus1_intensity=minus,m_minus1_nominal_intensity=minus,m_minus1_ratio=minus/m if minus is not None and m>0 else None)
    aliases={};independent={};shared_edges=[]
    code_members={}
    for index,row in enumerate(records):code_members.setdefault(str(row['code']),[]).append(index)
    def scan_ids(i,j):
        # Inspect every source scan in the overlapping peak, not just apex +/-3.
        lo=max(starts[i],starts[j]);hi=min(ends[i],ends[j])
        return range(int(rt.searchsorted(lo,'left')),int(rt.searchsorted(hi,'right')))
    dominant_cache={}
    theory_cache={}
    def dominant_scan(i):
        # The candidate's actual strongest M scan can differ from its discovery
        # scan or from a competing candidate's detection apex.
        if i not in dominant_cache:
            ids=range(int(rt.searchsorted(starts[i],'left')),
                      int(rt.searchsorted(ends[i],'right')))
            dominant_cache[i]=max(ids,key=lambda k:measured(k,targets[i])[0],default=int(apex[i]))
        return dominant_cache[i]
    @lru_cache(maxsize=262144)
    def resolved_peak(k,target):
        peak=measured(k,target)[2]
        if not peak['present'] or not peak['source_apices']:return peak
        # A stronger neighboring isotope must not hide a weaker, resolved
        # monoisotopic centroid belonging to the current hypothesis.
        source=min(peak['source_apices'],key=lambda p:(abs(p[1]-target),-p[2],p[0]))
        return dict(peak,source_index=source[0],mz=source[1],height=source[2])
    @lru_cache(maxsize=262144)
    def parent_source(k,parent_m,offset,z):
        mono=resolved_peak(k,parent_m)
        if not mono['present']:return None
        # A higher isotope cannot be attributed through a missing leading
        # parent isotope. In particular M+2 requires observed parent M+1.
        for earlier in range(1,offset):
            prefix=measured(k,parent_m+earlier*C13/z)[2]
            if not prefix['source_apices']:return None
            prior=min(prefix['source_apices'],key=lambda p:abs(p[1]-(mono['mz']+earlier*C13/z)))
            tolerance=z*float(method.get('spacing_tolerance_mz',.0015))+parent_m*z*float(method.get('spacing_tolerance_ppm',15.))*1e-6
            if abs((prior[1]-mono['mz'])*z-earlier*C13)>tolerance:return None
        peak=measured(k,parent_m+offset*C13/z)[2]
        if not peak['source_apices']:return None
        source=min(peak['source_apices'],key=lambda p:abs(p[1]-(mono['mz']+offset*C13/z)))
        error=abs((source[1]-mono['mz'])*z-offset*C13)
        tolerance=z*float(method.get('spacing_tolerance_mz',.0015))+parent_m*z*float(method.get('spacing_tolerance_ppm',15.))*1e-6
        return (source,error) if error<=tolerance else None
    from .fuc_neuac_priority import preference as fuc_preference,minus_evidence
    fuc_enabled=(mode=='Glycan' and method.get('extraction_mode_type','Glycan')=='Glycan'
                 and method.get('m_minus1_enabled',True))
    # The heavy 2-Fuc hypothesis is evaluated before any lighter alternative.
    if fuc_enabled:
        links.sort(key=lambda edge:(fuc_preference(records[edge[0]],records[edge[1]]) is not True,edge))
    minus_checks={}
    def checked_minus(index):
        if index not in minus_checks:
            mono=np.array([measured(k,targets[index])[0] for k in range(len(rt))])
            minus=np.array([measured(k,targets[index]-C13/zs[index])[0] for k in range(len(rt))])
            minus_checks[index]=minus_evidence(rt,minus,mono,starts[index],ends[index])
        return minus_checks[index]
    for i,j,shift in links:
        fuc_pair=fuc_enabled and fuc_preference(records[i],records[j]) is True and shift==1
        if fuc_pair:
            # Explicitly check the Fuc-rich member first, then Neu5Ac-rich.
            checks=[(i,checked_minus(i)),(j,checked_minus(j))]
            for index,check in checks:
                result[index]['near_mass_fuc_rule']='assessed: '+json.dumps(check,sort_keys=True)
        z=zs[i];parent_m=masses[j]/z+PROTON
        lo=max(starts[i]-.7,starts[j]-.7);hi=min(ends[i]+.7,ends[j]+.7)
        ids=list(range(int(rt.searchsorted(lo,'left')),int(rt.searchsorted(hi,'right'))))
        if not ids:continue
        events=[];full_events=[];evidence=set();source_trace=[];spacing=[];parent_ratios=[];high=[];low=[];shared_source_scans=set()
        unique_m0=False;independent_pair=False;independent_scans=set()
        spacing_tol=lambda mz:float(method.get('spacing_tolerance_mz',.0015))+mz*float(method.get('spacing_tolerance_ppm',15.))*1e-6
        from .pipeline import _theoretical_envelope
        library_name=records[i]['library_name']
        if library_name not in theory_cache:
            theory_cache[library_name]=_theoretical_envelope(library_name,1)
        theory=theory_cache[library_name]
        for k in ids:
            hm,_,_=measured(k,targets[i]);pm,_,_=measured(k,parent_m)
            minus=measured(k,targets[i]-C13/z)[0] if method.get('m_minus1_enabled',True) else None
            high.append(hm);low.append(pm);channels=[];unique_channels={}
            for offset in range(4):
                own=resolved_peak(k,targets[i]+offset*C13/z)
                origin=parent_source(k,parent_m,shift+offset,z)
                borrowed=origin[0] if origin else None
                # Inspect every competing centroid, including when the strict
                # leading-isotope parent_source() cannot resolve an envelope.
                parent_ids={p[0] for p in measured(k,parent_m+(shift+offset)*C13/z)[2]['source_apices']}
                distinct=[p for p in own['source_apices'] if p[0] not in competing_sources(i,k,offset,z)]
                if fuc_pair:
                    actual_sources=set()
                    for competitor,delta in by_child.get(i,()):
                        origin_actual=parent_source(k,masses[competitor]/z+PROTON,delta+offset,z)
                        if origin_actual:actual_sources.add(origin_actual[0][0])
                    distinct=[p for p in own['source_apices'] if p[0] not in actual_sources]
                unique_channels[offset]=distinct
                if offset==0 and starts[i]<=rt[k]<=ends[i] and distinct:unique_m0=True
                same=bool(own['present'] and own['source_index'] in parent_ids)
                if same:shared_source_scans.add(int(k))
                # Keep every source value in a compact positional record;
                # construct named audit objects only for the selected trace.
                channels.append((offset,shift+offset,
                    own['source_index'],borrowed[0] if borrowed else None,
                    float(own['mz']) if own['present'] else None,
                    borrowed[1] if borrowed else None,same,
                    sorted(parent_ids),[p[0] for p in distinct]))
                if origin:spacing.append(origin[1])
            parent_mono=resolved_peak(k,parent_m)
            parent_first=resolved_peak(k,parent_m+C13/z)
            parent_supported=(parent_mono['present'] and parent_first['present'] and
                abs(parent_first['mz']-parent_mono['mz']-C13/z)<=spacing_tol(parent_m) and
                parent_mono['source_index'] not in competing_sources(j,k,0,z) and
                parent_first['source_index'] not in competing_sources(j,k,1,z))
            shifted=bool(parent_supported and channels[0][6] and channels[1][6])
            full_shared=bool(shifted and all(c[6] and c[2]==c[3] for c in channels))
            if fuc_pair and full_shared and starts[i]<=rt[k]<=ends[i]:
                # Do not accept a coincident noise pair as a complete parent.
                parent_name=records[j]['library_name']
                if parent_name not in theory_cache:theory_cache[parent_name]=_theoretical_envelope(parent_name,1)
                expected=max(float(theory_cache[parent_name][1]),.02)
                ratio=parent_first['height']/max(parent_mono['height'],1.)/expected
                if .35<=ratio<=2.8:full_events.append(k)
            if shifted:
                events.append(k)
                prev=measured(k,parent_m+(shift-1)*C13/z)[0]
                current=measured(k,parent_m+shift*C13/z)[0]
                if mode!='RNA' and method.get('m_minus1_enabled',True) and current>0:parent_ratios.append(prev/current)
            # A distinct M alone can be noise. Independent M and M+1 must
            # occupy separate actual centroids with a credible spacing and
            # the existing M+1 ratio envelope gate.
            if starts[i]<=rt[k]<=ends[i]:
                for m in unique_channels[0]:
                    for m1 in unique_channels[1]:
                        ratio_ok=(mode=='RNA' or .35<=m1[2]/max(m[2],1.0)/max(float(theory[1]),.02)<=2.8)
                        if abs(m1[1]-m[1]-C13/z)<=spacing_tol(targets[i]) and ratio_ok:
                            independent_pair=True;independent_scans.add(k);break
                    if k in independent_scans:break
            scan_id_values=method.get('_scan_ids',())
            source_minus=minus if method.get('m_minus1_enabled',True) else None
            source_trace.append((int(k),str(scan_id_values[k]) if k<len(scan_id_values) else f'ms1_index={k}',float(rt[k]),
                source_minus,hm,source_minus/hm if source_minus is not None and np.isfinite(source_minus) and hm>0 else None,
                bool(source_minus is not None and np.isfinite(source_minus) and hm>0 and source_minus/hm>=2.),shifted,
                all(channel[6] for channel in channels),channels))
        if fuc_pair:
            # One resolved scan at a boundary can be noise or another peak.
            supported={k for k in independent_scans if abs(rt[k]-rt[dominant_scan(i)])<=.55}
            independent_pair=bool(len(supported)>=3 and any(k+1 in supported for k in supported))
        if independent_pair:evidence.add('independent M0/M+1 centroid envelope')
        # An independently observed charge need not belong to the same near-mass
        # union: it can be spectrally resolved where the competing charge is not.
        for other in code_members[str(records[i]['code'])]:
            if zs[other]==z or not coelute(i,other):continue
            oz=zs[other];ot=targets[other];op=masses[j]/oz+PROTON
            for k in scan_ids(i,other):
                own=[resolved_peak(k,ot+offset*C13/oz) for offset in (0,1)]
                if not all(peak['present'] for peak in own):continue
                borrowed=[competing_sources(i,k,offset,oz) for offset in (0,1)]
                if all(peak['source_index'] not in parents for peak,parents in zip(own,borrowed)) and abs(own[1]['mz']-own[0]['mz']-C13/oz)<=spacing_tol(ot):
                    evidence.add('independent charge z'+str(oz));break
        h=np.asarray(high);l=np.asarray(low)
        corr=float(np.corrcoef(h,l)[0,1]) if len(ids)>1 and np.std(h)>0 and np.std(l)>0 else 0.
        ratio=float(np.median(parent_ratios)) if parent_ratios else np.nan
        lb,ub=ratio_bounds(mode,z,shift,method)
        # Ratios, including M-1/M >=2, and chromatographic correlation are
        # recorded only. None is a necessary or sufficient exclusion gate.
        k=min(events or ids,key=lambda k:abs(rt[k]-times[i]))
        hm=measured(k,targets[i])[0];minus=measured(k,targets[i]-C13/z)[0] if method.get('m_minus1_enabled',True) else None
        data=dict(near_mass_parent=str(records[j]['code'])+'|z'+str(zs[j])+'|'+format(times[j],'.9f'),
            m_intensity=hm,m_minus1_intensity=minus,m_minus1_nominal_intensity=minus,
            m_minus1_ratio=minus/hm if minus is not None and np.isfinite(minus) and hm>0 else None,near_mass_mminus1_ge2=bool(minus is not None and np.isfinite(minus) and hm>0 and minus/hm>=2.),
            near_mass_parent_ratio=ratio,near_mass_ratio_min=lb,near_mass_ratio_max=ub,
            near_mass_shared_scans=len(events),near_mass_full_cluster_scans=len(full_events) if fuc_pair else len(events),near_mass_shift=int(shift),
            near_mass_shape_correlation=corr,near_mass_spacing_error=float(np.median(spacing)) if spacing else np.nan,
            near_mass_source_trace=source_trace)
        proven=bool(events)
        if fuc_pair:
            # Full sustained source identity near the actual apex is required;
            # M-1 presence or shared M/M+1 windows alone never proves an alias.
            runs={k for k in full_events if k+1 in full_events and k+2 in full_events}
            qualified={q for k in runs for q in (k,k+1,k+2)}
            proven=bool(checks[0][1]['present'] and qualified and any(abs(k-dominant_scan(i))<=1 for k in qualified))
        dominant_trace=next((entry for entry in source_trace if entry[0]==dominant_scan(i)),None)
        dominant_borrowed=bool(dominant_trace and dominant_trace[7]
            and dominant_trace[9][0][6]
            and not dominant_trace[9][0][8])
        if shared_source_scans:shared_edges.append((i,j,shift,z,sorted(shared_source_scans)))
        if evidence:
            independent.setdefault(i,[]).extend(sorted(evidence))
            # Keep an evidence-rich pair rather than overwriting it with an
            # unrelated, unsupported alternative parent in the same mass group.
            if len(events)>=result[i]['near_mass_full_cluster_scans']:
                result[i].update(data,near_mass_independent_evidence='; '.join(sorted(evidence)),
                    near_mass_reason='retain independently resolved coeluting evidence')
        elif proven and (not unique_m0 or dominant_borrowed):
            # A solitary M0 at a distant edge of this detection interval does
            # not rescue a peak whose strongest actual M scan is the parent's
            # shifted isotope and lacks an independent M0/M+1 envelope.
            quality=(len(events),-abs(apex[i]-apex[j]),-j)
            if i not in aliases or quality>aliases[i][0]:aliases[i]=(quality,j,data,shift)
        elif proven:
            result[i].update(data,near_mass_reason='ambiguous shifted envelope; distinct M0 without confirmed independent envelope')
        elif result[i]['near_mass_source_trace']=='[]':
            result[i].update(data,near_mass_reason='2Fuc/Neu5Ac: no sustained complete shifted-source proof; retain with ambiguity' if fuc_pair else 'no complete four-channel shared cluster; retain candidate')
    for i,(_,j,data,shift) in aliases.items():
        # Independence relative to an unrelated alternative parent does not
        # veto a complete shared-source proof for this particular parent.
        result[i].update(data,near_mass_excluded=True,near_mass_independent_evidence='',
            near_mass_reason=('2Fuc/Neu5Ac confirmed sustained four-channel alias; ' if fuc_enabled and fuc_preference(records[i],records[j]) is True else '')+'confirmed M+'+str(shift)+' shifted channels at dominant M apex or no independent M0: B M/M+1 share A M+'+str(shift)+'/M+'+str(shift+1)+'; no independent M0 envelope or charge; M-1/M is auxiliary')
    # All retained coeluters with overlapping measured windows receive a
    # reciprocal ion-ownership plan. Each raw centroid/profile point can then
    # belong to only the closest demonstrated molecular envelope.
    planned=[[] for _ in records]
    proven_pairs={(i,j,shift) for i,j,shift,_,_ in shared_edges}
    for i,j,shift in links:
        if result[i]['near_mass_excluded'] or result[j]['near_mass_excluded']:continue
        z=zs[i];parent_m=masses[j]/z+PROTON;own_masses=[];parent_masses=[];supported=0
        lo=max(starts[i],starts[j]);hi=min(ends[i],ends[j])
        short=min(ends[i]-starts[i],ends[j]-starts[j])
        old=(abs(apex[i]-apex[j])<=2 and short>0 and hi-lo>=.8*short and lo<=times[i]<=hi and lo<=times[j]<=hi)
        if not old and (i,j,shift) not in proven_pairs:continue
        ids=list(scan_ids(i,j))
        for k in ids:
            mono=resolved_peak(k,parent_m);_,_,heavy=measured(k,parent_m+shift*C13/z);hm,_,own=measured(k,targets[i])
            if not mono['present'] or not heavy['present'] or hm<=0:continue
            heavy_peak=min(heavy['apices'],key=lambda p:abs(p[0]-(mono['mz']+shift*C13/z))) if heavy['apices'] else None
            if heavy_peak is None or abs(heavy_peak[0]-targets[i])>targets[i]*ppm*1e-6:continue
            supported+=1;parent_masses.append((mono['mz']-PROTON)*z)
            separate=[p for p in own['apices'] if abs(p[0]-heavy_peak[0])>1e-6]
            if separate:
                expected=targets[i]*(mono['mz']/parent_m);mass,_=min(separate,key=lambda p:abs(p[0]-expected));own_masses.append((mass-PROTON)*z)
            # Independent evidence may occur only in M+1..M+3, while M itself
            # is unresolved. Anchor its neutral mass from that resolved channel.
            for offset in (1,2,3):
                origin=parent_source(k,parent_m,shift+offset,z)
                if origin is None:continue
                own_peak=measured(k,targets[i]+offset*C13/z)[2]
                separate=[p for p in own_peak['source_apices'] if p[0]!=origin[0][0]]
                if separate:
                    expected=(targets[i]+offset*C13/z)*(mono['mz']/parent_m)
                    _,mass,_=min(separate,key=lambda p:abs(p[1]-expected))
                    own_masses.append((mass-PROTON)*z-offset*C13)
        if supported<1 and (i,j,shift) not in proven_pairs:continue
        if not own_masses:
            # A resolved charge can supply B's measured neutral-mass anchor
            # even when B and A's isotope are unresolved at this charge.
            for other in code_members[str(records[i]['code'])]:
                if zs[other]==z or not coelute(i,other):continue
                oz=zs[other];ot=targets[other];op=masses[j]/oz+PROTON
                for k in scan_ids(i,other):
                    peaks=[resolved_peak(k,ot+offset*C13/oz) for offset in (0,1)]
                    if not all(peak['present'] for peak in peaks):continue
                    origins=[parent_source(k,op,shift+offset,oz) for offset in (0,1)]
                    if all(origin is None or peak['source_index']!=origin[0][0] for peak,origin in zip(peaks,origins)):
                        own_masses.append((peaks[0]['mz']-PROTON)*oz)
        h=np.array([measured(k,targets[i])[0] for k in ids]);l=np.array([measured(k,parent_m)[0] for k in ids])
        corr=float(np.corrcoef(h,l)[0,1]) if np.std(h)>0 and np.std(l)>0 else 0.
        parent_mass=float(np.median(parent_masses)) if parent_masses else float(masses[j])
        own_mass=float(np.median(own_masses)) if own_masses else float(masses[i])*parent_mass/float(masses[j])
        common=dict(charge=int(z),rt_start=float(lo),rt_end=float(hi),anchor_mass=parent_mass,profile=bool(profile),
                    source_checked=True,spacing_tolerance_mz=float(method.get('spacing_tolerance_mz',.0015)),
                    spacing_tolerance_ppm=float(method.get('spacing_tolerance_ppm',15.)))
        def feature_key(index):return str(records[index]['code'])+'|z'+str(zs[index])+'|'+format(times[index],'.9f')
        def quality(index):
            r=records[index];return (min(100.,max(0.,_float(r,'score_physics_total'),_float(r,'score_model_total'))),_float(r,'isotope_cosine'),_float(r,'height'),-abs(_float(r,'ppm')),-index)
        prefer_parent=quality(j)>=quality(i)
        # Strategy A is a Glycan-only tie preference, never a rejection gate.
        # Scientific evidence and actual centroid mass fit retain precedence.
        if (mode=='Glycan' and method.get('extraction_mode_type','Glycan')=='Glycan'
                and method.get('m_minus1_enabled',True)):
            from .glycan_composition_priority import prefer_parent_on_tie,composition_prior
            parent_quality,child_quality=quality(j)[:-1],quality(i)[:-1]
            preference=prefer_parent_on_tie(records[j],records[i],parent_quality,child_quality)
            if preference is not None:
                original=prefer_parent;prefer_parent=preference
                print('GLYCAN_COMPOSITION_TIE',feature_key(j),feature_key(i),
                      'evidence=',parent_quality,'parent_prior=',composition_prior(records[j].get('glycan_composition','')),
                      'child_prior=',composition_prior(records[i].get('glycan_composition','')),
                      'prefer_parent_before=',original,'prefer_parent_after=',prefer_parent,flush=True)
        if fuc_enabled and fuc_preference(records[i],records[j]) is True:
            prefer_parent=False
        high=dict(common,parent_code=str(records[j]['code']),parent_feature_key=feature_key(j),parent_mass=float(masses[j]),
                  parent_quant_mass=zs[j]*(_float(records[j],'observed_mz',targets[j])-PROTON),
                  parent_observed_mass=parent_mass,own_observed_mass=own_mass,shift=int(shift),
                  own_mass_source='resolved_envelope_or_charge' if own_masses else 'theoretical_calibrated',prefer_other_on_tie=prefer_parent)
        low=dict(common,parent_code=str(records[i]['code']),parent_feature_key=feature_key(i),parent_mass=float(masses[i]),
                 parent_quant_mass=zs[i]*(_float(records[i],'observed_mz',targets[i])-PROTON),
                 parent_observed_mass=own_mass,own_observed_mass=parent_mass,shift=-int(shift),
                 own_mass_source='resolved_mono',prefer_other_on_tie=not prefer_parent)
        # Reciprocal plans compare native source membership in the actual pool.
        # A missing or unassigned competitor can never become a phantom owner.
        # A newly discovered shifted B hypothesis must not make the
        # independently detected parent A lose its own native channels.
        # Preserve the original reciprocal plans for original competitors;
        # extended RT links constrain only B's borrowed channels.
        assignments=((i,high),(j,low)) if old and supported>=1 else ((i,high),)
        for target,plan in assignments:
            # Only the target glycan can inherit this plan. The previous
            # full-record walk tested and rejected every other glycan here.
            for member in code_members[str(records[target]['code'])]:
                r=records[member]
                ml=max(starts[member],starts[target]);mh=min(ends[member],ends[target]);ms=min(ends[member]-starts[member],ends[target]-starts[target])
                if (r['code']==records[target]['code'] and abs(apex[member]-apex[target])<=2 and ms>0 and mh-ml>=.8*ms and ml<=times[member]<=mh and ml<=times[target]<=mh):
                    if plan not in planned[member]:planned[member].append(plan)
    for i,entries in enumerate(planned):
        if entries:result[i]['near_mass_exclude_ions']=json.dumps(entries,separators=(',',':'))
    # Serialize only the trace selected by the unchanged parent competition.
    for row in result:
        if isinstance(row['near_mass_source_trace'],list):
            channel_fields=('b_isotope','a_isotope','b_source','a_source','b_mz','a_mz','shared','parent_source_indices','independent_source_indices')
            trace_fields=('scan_index','scan_id','rt','m_minus1','m','m_minus1_ratio','m_minus1_ge2','shifted_pair','full_cluster_shared','channels')
            trace=[dict(zip(trace_fields,(*entry[:9],[dict(zip(channel_fields,channel)) for channel in entry[9]])))
                   for entry in row['near_mass_source_trace']]
            row['near_mass_source_trace']=json.dumps(trace,separators=(',',':'),allow_nan=False)
    print(f'NEAR_MASS_MEMO resolved={resolved_peak.cache_info()} parent={parent_source.cache_info()}',flush=True)
    return result


def assess(records,rt,scans,mode='Glycan',ppm=10.,method=None,profile=False):
    from .near_mass_parallel import assess_parallel
    try:
        return assess_parallel(records,rt,scans,mode,ppm,method,profile)
    except (OSError,RuntimeError,MemoryError) as exc:
        # Assessment has no output writes or input mutations; a failed pool
        # can safely run the complete serial path before anything is exported.
        print(f'NEAR_MASS_PARALLEL fallback={type(exc).__name__}: {exc}',flush=True)
        return _assess_serial(records,rt,scans,mode,ppm,method,profile)


def write_audit(records,evidence,mode):
    if _AUDIT_PATH is None:return
    selected=[]
    for row,extra in zip(records,evidence):
        if not extra['near_mass_group']:continue
        selected.append(dict(Mode=mode,Code=row['code'],RT=row['rt'],Charge=row['charge'],Theoretical_mz=row['theoretical_mz'],Observed_mz=row.get('observed_mz'),Score=row.get('score'),**extra))
    if not selected:return
    _AUDIT_PATH.parent.mkdir(parents=True,exist_ok=True)
    frame_fields=list(selected[0]);exists=_AUDIT_PATH.exists()
    with _AUDIT_PATH.open('a' if exists else 'w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=frame_fields)
        if not exists:writer.writeheader()
        writer.writerows(selected)


def filter_frame(df,mzml,method):
    method=dict(method,m_minus1_enabled=False)
    from .pipeline import load_ms1
    t,scans=load_ms1(mzml,None if method.get('full_rt',True) else method.get('rt_min'),None if method.get('full_rt',True) else method.get('rt_max'),None if method.get('full_mz',True) else method.get('mz_min'),None if method.get('full_mz',True) else method.get('mz_max'))
    records=df.to_dict('records');evidence=assess(records,t,scans,'RNA',float(method.get('ppm',10)),method,profile_source(mzml));out=df.copy()
    for key in evidence[0] if evidence else []:out[key]=[e[key] for e in evidence]
    write_audit(records,evidence,'RNA');return out
