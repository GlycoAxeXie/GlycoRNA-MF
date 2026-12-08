"""Experimental raw-MS1 quantitation; never consumes reference volumes.
The independent mode uses measured neutral mass and shared raw isotope support.
v0.55 uses a dominant charge anchor and charge-local isotope rescue.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d

def _bounds(y,p,threshold,valley):
 l=r=p;pk=y[p]
 while l>0 and y[l-1]>pk*threshold:
  if l<p-1 and y[l-1]>y[l]*valley:break
  l-=1
 while r<len(y)-1 and y[r+1]>pk*threshold:
  if r>p+1 and y[r+1]>y[r]*valley:break
  r+=1
 return max(0,min(l,p-1)),min(len(y)-1,max(r,p+1))

def _validate(t,A):
 t=np.asarray(t,float);A=np.asarray(A,float)
 if A.ndim!=2 or len(t)!=len(A):raise ValueError('Expected scans x ions')
 if len(t)<3 or not np.all(np.isfinite(t)) or np.any(np.diff(t)<=0):raise ValueError('At least 3 strictly increasing finite RTs required')
 if np.any(A<0) or not np.all(np.isfinite(A)):raise ValueError('Intensities must be finite and nonnegative')
 return t,A

def integrate_precision(f,t,A,targets,threshold=.04,valley=1.,bg=.45,corr=.5,apex_tol=2,anchor_ratio=2.,require_anchor_mono=False,envelope_guard=False,strict_isotopes=False,centroid_mz=None,spacing_tolerance_mz=.0025,spacing_tolerance_ppm=7.,high_isotope_factor=2.8,mass_uncertainty=.6,mass_guard=True,rescue_max_isotope=3,consistency_factor=2.,glyconuc_boundary=False):
 """Independent estimator. `f` is the detected feature, not a CEF record.

 Dimensions, ion masses, intensities, observed apex and detected charge alone
 determine volume. Values such as f['volume'] never enter the computation.
 """
 t,A=_validate(t,A);targets=np.asarray(targets,float)
 mask=(targets[:,0]==1)&(targets[:,2]>=0)
 if glyconuc_boundary:mask &= targets[:,2]!=2
 A=A[:,mask];targets=targets[mask]
 rejected=[];rejected_ions=[]
 if centroid_mz is not None and mass_guard:
  from glycanextract.core.pipeline import _theoretical_envelope
  A=A.copy();obs=np.asarray(centroid_mz,float)[:,mask];c=abs(t-f['rt']).argmin();near=abs(t-f['rt'])<=.15;sm=gaussian_filter1d(A,.65,axis=0);hs=sm[max(0,c-1):min(len(t),c+2)].max(axis=0);theory=_theoretical_envelope(f['library_name'],int(np.max(targets[:,2])))
  mean=np.sum(np.nan_to_num(obs[near])*A[near],axis=0)/np.maximum(A[near].sum(axis=0),1.)
  for z in np.unique(targets[:,1]):
   js=np.flatnonzero(targets[:,1]==z);first=js[targets[js,2]<3];weights=A[near][:,first].sum(axis=0)
   mono=np.average(mean[first]-targets[first,2]*1.00335483507/z,weights=weights) if weights.sum()>0 else 0.
   amp=np.median(hs[first]/theory[:len(first)]);expected=mono+targets[js,2]*1.00335483507/z;
   residual=mean[first]-targets[first,2]*1.00335483507/z
   coherent=np.ptp(residual)<=consistency_factor*(spacing_tolerance_mz+mono*spacing_tolerance_ppm*1e-6)
   extra=mass_uncertainty/np.sqrt(np.maximum(hs[js],100.))*(targets[js,2]<=rescue_max_isotope)*coherent
   tol=spacing_tolerance_mz+expected*spacing_tolerance_ppm*1e-6+extra
   for j,m,expected_m,allowed in zip(js,mean[js],expected,tol):
    k=int(targets[j,2]);reason='spacing' if abs(m-expected_m)>allowed else 'high-isotope abundance' if k>=3 and hs[j]>max(100.,high_isotope_factor*amp*theory[k]) else ''
    if reason:A[:,j]=0.;rejected_ions.append(f'z{int(z)}:iso{k}:{reason}')
 if envelope_guard:
  from glycanextract.core.pipeline import _theoretical_envelope
  A=A.copy(); sm=gaussian_filter1d(A,.65,axis=0);c=abs(t-f['rt']).argmin();near=slice(max(0,c-1),min(len(t),c+2));theory=_theoretical_envelope(f['library_name'],3)
  for z in np.unique(targets[:,1]):
   js=np.flatnonzero((targets[:,1]==z)&(targets[:,2]<3))
   if len(js)<(2 if glyconuc_boundary else 3):continue
   obs=sm[near][:,js].max(axis=0);rel=obs/max(obs[0],1.)
   envelope_theory=theory[targets[js,2].astype(int)] if glyconuc_boundary else theory[:3]
   cos=float(np.dot(rel,envelope_theory)/max(np.linalg.norm(rel)*np.linalg.norm(envelope_theory),1e-9))
   valid=cos>=.9 and .35<=rel[1]/theory[1]<=2.8 and (glyconuc_boundary or .25<=rel[2]/theory[2]<=3.5)
   if int(z)!=int(f['charge']) and not valid:
    A[:,targets[:,1]==z]=0.;rejected.append(int(z))
 sm0=gaussian_filter1d(A,.65,axis=0);c=abs(t-f['rt']).argmin();sl0=slice(max(0,c-1),min(len(t),c+2));hs={int(z):sm0[sl0][:,(targets[:,1]==z)&(targets[:,2]<3)].sum(axis=1).max(initial=0) for z in np.unique(targets[:,1])}
 if require_anchor_mono:
  # A secondary family cannot anchor a feature using M+1/M+2 alone.
  # Overlapping isotope ions can be strong while the proposed M is absent.
  for z in hs:
   mono=(targets[:,1]==z)&(targets[:,2]==0)
   if sm0[sl0][:,mono].max(initial=0)<max(1.,.015*hs[z]):hs[z]=0.
 best=max(hs,key=hs.get)
 if glyconuc_boundary:
  for z in hs:
   mono=(targets[:,1]==z)&(targets[:,2]==0)
   if not A[sl0][:,mono].max(initial=0)>0:hs[z]=0.
  best=max(hs,key=hs.get)
 if hs[best]>anchor_ratio*hs[int(f['charge'])]:f={**f,'charge':best}
 if len(targets)!=A.shape[1]:raise ValueError('Target count differs from ion count')
 rep=np.flatnonzero((targets[:,0]==1)&(targets[:,1]==int(f['charge']))&(targets[:,2]==0))[0]
 sm=sm0;center=abs(t-f['rt']).argmin();p=max(0,center-1)+sm[max(0,center-1):min(len(t),center+2),rep].argmax();ref=sm[:,rep];sl=slice(max(0,p-5),min(len(t),p+6));r=ref[sl];b=sm[sl]
 co=((b-b.mean(axis=0))*(r-r.mean())[:,None]).sum(axis=0)/np.maximum(np.linalg.norm(b-b.mean(axis=0),axis=0)*np.linalg.norm(r-r.mean()),1e-20)
 lo=max(0,p-2);hi=min(len(t),p+3);aps=lo+sm[lo:hi].argmax(axis=0);rel=sm[aps,np.arange(A.shape[1])]/max(ref[p],1.)
 selected=(targets[:,0]==1)&(co>=corr)&(rel>=.003)&(abs(aps-p)<=apex_tol);selected[rep]=True
 for z in (1,2,3):
  js=np.flatnonzero((targets[:,0]==1)&(targets[:,1]==z));first=js[targets[js,2]<3]
  if selected[first].sum()>=2:
   selected[js]|=(rel[js]>=.003)&(co[js]>=(corr if strict_isotopes else -.1))&(abs(aps[js]-p)<=(apex_tol if strict_isotopes else 3))
 # Rescue a complete, coherent charge-local envelope when its shape differs
 # modestly from the representative charge but its low-order ions co-elute.
 for z in np.unique(targets[:,1]):
  js=np.flatnonzero((targets[:,0]==1)&(targets[:,1]==z));first=js[targets[js,2]<3]
  if len(first)<(2 if glyconuc_boundary else 3):continue
  b0=sm[sl,first[0]];b1=sm[sl,first[1]]
  if min(rel[first])<.015 or max(abs(aps[first]-p))>1:continue
  c1=np.corrcoef(b0,b1)[0,1] if np.std(b0)>0 and np.std(b1)>0 else 0
  if glyconuc_boundary:
   if c1>.9:selected[first]=True
  else:
   b2=sm[sl,first[2]]
   c2=np.corrcoef(b0,b2)[0,1] if np.std(b0)>0 and np.std(b2)>0 else 0
   if min(c1,c2)>.9:selected[first]=True
 # An associated charge requires at least two low-order isotope channels.
 # Stop the chain after two consecutive absent channels; do not count an
 # isolated high isotope as a molecular-feature ion.
 for z in (1,2,3):
  js=np.flatnonzero((targets[:,0]==1)&(targets[:,1]==z));first=js[targets[js,2]<3]
  if z!=int(f['charge']) and selected[first].sum()<2:selected[js]=False
  for k in range(3,len(js)):
   if not selected[js[k-1]] and not selected[js[k-2]]:selected[js[k]]=False
 selected[rep]=True
 y=np.maximum(A-bg*np.quantile(A,.05,axis=0),0);ss=gaussian_filter1d(y,.65,axis=0)
 from .glyconuc_integration_bounds import bounds as glyconuc_bounds
 refjs=(np.flatnonzero(selected) if glyconuc_boundary else np.flatnonzero((targets[:,0]==1)&(targets[:,1]==int(f['charge']))&(targets[:,2]<3)))
 common=ss[:,refjs].sum(axis=1);cp=max(0,p-1)+common[max(0,p-1):min(len(t),p+2)].argmax()
 cl,cr=(glyconuc_bounds(common,cp,threshold) if glyconuc_boundary else _bounds(common,cp,threshold,valley))
 volumes=[];bs=[];details=[]
 for j in np.flatnonzero(selected):
  ap=max(0,p-1)+ss[max(0,p-1):min(len(t),p+2),j].argmax();l,r=((cl,cr) if glyconuc_boundary else _bounds(ss[:,j],ap,threshold,valley));l=max(l,cl);r=min(r,cr);v=float(np.trapezoid(y[l:r+1,j],t[l:r+1]*60)) if r>l else 0.;volumes.append(v);bs.append((l,r));details.append(dict(charge=int(targets[j,1]),isotope=int(targets[j,2]),mz=float(targets[j,3]),volume=v,rt_start=float(t[l]),rt_end=float(t[r]),correlation=float(co[j]),apex_offset_scans=int(aps[j]-p)))
 js=np.flatnonzero(selected)
 import json
 return dict(volume=float(sum(volumes)),quant_height=float(A[max(0,p-1):min(len(t),p+2),js].max()),quant_ion_count=len(js),quant_rt_start=float(t[min(l for l,r in bs)]),quant_rt_end=float(t[max(r for l,r in bs)]),quant_apex_rt=float(t[p]),quant_ions=';'.join(f'1M:z{int(targets[j,1])}:iso{int(targets[j,2])}@{targets[j,3]:.5f}' for j in js),quant_ion_details=json.dumps(details,separators=(',',':')),quant_rejected_charges=';'.join(map(str,rejected)),quant_rejected_ions=';'.join(rejected_ions))
