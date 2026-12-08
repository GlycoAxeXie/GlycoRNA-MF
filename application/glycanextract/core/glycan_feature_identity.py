"""Group coeluting charge hypotheses before native molecular-feature integration.

Candidate scores and population are retained; one owner per chromatographic
lobe receives molecular Volume and its representative-charge M area. Different
codes are grouped only with identical measured isotope evidence. Separated
isomers and RNA's return_all_candidates path are untouched.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d

PROTON=1.007276466621


def group_charge_features(candidates,rt,trace_getter,ppm=10.,observed_trace_getter=None,composition_getter=None):
    rt=np.asarray(rt,float)
    # Keep the pre-existing ownership ordering when the displayed Glycan Score
    # switches to five components. The legacy channels never set final Score.
    order=sorted(range(len(candidates)),key=lambda i:(float(np.clip(max(candidates[i].score_physics_total,candidates[i].score_model_total),0,100)),candidates[i].height,-i),reverse=True)
    profiles={};raw_profiles={}
    def profile(a):
        key=(a.code,a.charge,a.theoretical_mz)
        if key not in profiles:
            raw_profiles[key]=np.asarray(trace_getter(a),float)
            profiles[key]=gaussian_filter1d(raw_profiles[key],1.)
        return profiles[key]
    def same(a,b):
        if a.code!=b.code:return False
        ma=a.charge*(a.theoretical_mz-PROTON);mb=b.charge*(b.theoretical_mz-PROTON)
        if abs(ma-mb)>max(abs(ma),abs(mb))*float(ppm)*1e-6:return False
        ia=int(np.argmin(abs(rt-a.rt)));ib=int(np.argmin(abs(rt-b.rt)))
        if abs(ia-ib)>2:return False
        lo=max(a.peak_start_rt,b.peak_start_rt);hi=min(a.peak_end_rt,b.peak_end_rt)
        shorter=min(a.peak_end_rt-a.peak_start_rt,b.peak_end_rt-b.peak_start_rt)
        if shorter<=0 or hi-lo<.8*shorter:return False
        if not (lo<=a.rt<=hi and lo<=b.rt<=hi):return False
        if a.charge==b.charge:return ia==ib
        mask=(rt>=lo)&(rt<=hi)
        if mask.sum()<5:return False
        u=profile(a)[mask];v=profile(b)[mask]
        if min(float(np.std(u)),float(np.std(v)))<=0:return False
        if np.count_nonzero(u>u.max()*.1)<3 or np.count_nonzero(v>v.max()*.1)<3:return False
        return bool(np.corrcoef(u,v)[0,1]>=.90)
    groups=[];bycode={}
    for i in order:
        a=candidates[i];group=None
        for g in bycode.get(a.code,[]):
            # Complete linkage prevents a chain of near RTs merging isomers.
            if all(same(a,candidates[j]) for j in g):group=g;break
        if group is None:
            group=[];groups.append(group);bycode.setdefault(a.code,[]).append(group)
        group.append(i)
    if observed_trace_getter is not None:
        # A second code is an alternative library hypothesis, not another
        # quantitative feature, only when the measured M/M+1/M+2 are identical.
        measured={}
        def isotope_mz(a,k):
            key=(a.code,a.charge,a.theoretical_mz,k)
            if key not in measured:measured[key]=np.asarray(observed_trace_getter(a,k),float)
            return measured[key]
        def shared_cluster(a,b):
            if a.code==b.code or a.charge!=b.charge:return False
            oa=float(getattr(a,'observed_mz',np.nan));ob=float(getattr(b,'observed_mz',np.nan))
            if not np.isfinite(oa+ob) or abs(oa-ob)>1e-6:return False
            ma=a.charge*(a.theoretical_mz-PROTON);mb=b.charge*(b.theoretical_mz-PROTON)
            if abs(ma-mb)>max(abs(ma),abs(mb))*float(ppm)*1e-6:return False
            ia=int(np.argmin(abs(rt-a.rt)));ib=int(np.argmin(abs(rt-b.rt)))
            if ia!=ib:return False
            lo=max(a.peak_start_rt,b.peak_start_rt);hi=min(a.peak_end_rt,b.peak_end_rt)
            shorter=min(a.peak_end_rt-a.peak_start_rt,b.peak_end_rt-b.peak_start_rt)
            if shorter<=0 or hi-lo<.8*shorter or not lo<=a.rt<=hi:return False
            mask=(np.arange(len(rt))>=max(0,ia-2))&(np.arange(len(rt))<=min(len(rt)-1,ia+2))&(rt>=lo)&(rt<=hi)
            if mask.sum()<3:return False
            profile(a);profile(b)
            u=raw_profiles[(a.code,a.charge,a.theoretical_mz)][mask];v=raw_profiles[(b.code,b.charge,b.theoretical_mz)][mask]
            if min(float(np.std(u)),float(np.std(v)))<=0 or np.corrcoef(u,v)[0,1]<.995:return False
            for k in range(3):
                x=isotope_mz(a,k)[mask];y=isotope_mz(b,k)[mask]
                left_valid=np.isfinite(x);right_valid=np.isfinite(y);valid=left_valid&right_valid
                # A drifting shared centroid may cross one theoretical ppm-window
                # edge in a tail scan; require identity on >=80% of supported scans.
                if valid.sum()<3 or valid.sum()<.8*max(left_valid.sum(),right_valid.sum()):return False
                if np.max(np.abs(x[valid]-y[valid]))>1e-6:return False
            return True
        merged=[];buckets={};anchors={}
        for g in groups:
            a=candidates[g[0]];key=(a.charge,int(np.argmin(abs(rt-a.rt))))
            target=None
            for h in buckets.get(key,[]):
                if all(shared_cluster(a,candidates[j]) for j in anchors[id(h)]):target=h;break
            if target is None:
                target=list(g);merged.append(target);buckets.setdefault(key,[]).append(target);anchors[id(target)]=[g[0]]
            else:
                target.extend(g);anchors[id(target)].append(g[0])
        groups=merged
    for n,g in enumerate(groups,1):
        owner=candidates[g[0]]
        owner_key=f'{owner.code}|z{owner.charge}|{owner.rt:.9f}'
        for i in g:
            a=candidates[i];a.glycan_quant_group=f'GF{n:06d}';a.glycan_quant_owner=owner_key
            a.glycan_quant_role='representative' if i==g[0] else 'charge_member'
            a.glycan_quant_member_count=len(g)
    return [candidates[g[0]] for g in groups]
