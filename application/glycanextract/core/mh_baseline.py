"""Data-supported chromatographic baseline for the final integration stage.

This is an MH-inspired, independently implemented model, not a reproduction of
Agilent's proprietary algorithms. The model is chosen from observed signal;
there is no default shoulder assignment.
"""
from __future__ import annotations

import numpy as np


def shape(t, smoothed, left, right, noise, raw=None):
    """Return a normalized baseline shape, model name and evidence.

    Linear valley baselines are the safe default. Skims are considered only
    when the left edge sits above noise on a parent tail, at least three scans
    support its descent, and the fits are better than a line on held-out tail
    scans. A positive slope is never interpreted as a decaying parent tail.
    """
    t=np.asarray(t,float);s=np.asarray(smoothed,float)
    n=right-left+1
    u=(t[left:right+1]-t[left])/max(t[right]-t[left],1e-12)
    linear=1-u
    if raw is None:raw=s
    if n<5 or left<4 or s[left]<=noise or float(raw[left])<=noise or s[left]>=s[left+1]:
        return linear,'valley_linear',{'reason':'no_supported_parent_tail'}
    before=s[left-4:left+1]
    dt=np.diff(t[left-4:left+1])
    slopes=np.diff(before)/dt
    if np.count_nonzero(slopes<0)<3 or np.median(slopes)>=0:
        return linear,'valley_linear',{'reason':'no_persistent_parent_descent'}
    # Fit the prior falling tail, then compare predictions on its last two
    # held-out points. Clipped values only avoid log(0), not a percentage rule.
    x=t[left-4:left+1]-t[left]
    train=slice(0,3);test=slice(3,5)
    candidates=[]
    tangent=np.polyfit(x[train],before[train],1)
    pred_t=np.polyval(tangent,x[test])
    if tangent[0]<0:
        candidates.append(('tangent_skim',float(np.mean((pred_t-before[test])**2)),
                           lambda zz:np.maximum(s[left]+tangent[0]*zz,0.)))
    positive=np.maximum(before,noise*0.1+1e-9)
    expfit=np.polyfit(x[train],np.log(positive[train]),1)
    if expfit[0]<0:
        pred_e=np.exp(np.polyval(expfit,x[test]))
        candidates.append(('exponential_skim',float(np.mean((pred_e-before[test])**2)),
                           lambda zz:s[left]*np.exp(expfit[0]*zz)))
        # A curved log-tail is accepted only when it predicts two genuinely
        # held-out scans better; neither held-out point is used in its fit.
        curved=np.polyfit(x[train],np.log(positive[train]),2)
        derivative=2*curved[0]*x+curved[1]
        if np.all(derivative<0):
            pred_n=np.exp(np.polyval(curved,x[test]))
            curved_error=float(np.mean((pred_n-before[test])**2))
            if curved_error < .75*float(np.mean((pred_e-before[test])**2)):
                candidates.append(('new_exponential_skim',curved_error,
                                   lambda zz:s[left]*np.exp(curved[0]*zz*zz+curved[1]*zz)))
    if not candidates:return linear,'valley_linear',{'reason':'invalid_tail_fit'}
    model,error,fn=min(candidates,key=lambda item:item[1])
    # The continuation must be smooth at the left valley and remain physically
    # plausible through the right edge. Otherwise retain a common valley line.
    zz=t[left:right+1]-t[left]
    continuation=np.asarray(fn(zz),float)
    if (not np.all(np.isfinite(continuation)) or continuation[-1]>s[right]+3*noise
            or continuation[1]>s[left]+3*noise):
        return linear,'valley_linear',{'reason':'tail_fit_exceeds_observation'}
    # Subtract the continuation's right-edge value so both neighboring peaks
    # meet the same baseline at their common valley. Convexity is preserved.
    denom=max(continuation[0]-continuation[-1],1e-12)
    curve=np.clip((continuation-continuation[-1])/denom,0,1)
    return curve,model,{'heldout_mse':error,'parent_slopes':slopes.tolist()}


def baseline(t, signal, left, right, factor=None):
    """A continuous endpoint-anchored curve for an unmodified raw ion trace."""
    t=np.asarray(t,float);signal=np.asarray(signal,float)
    if factor is None:
        factor=(t[right]-t[left:right+1])/max(t[right]-t[left],1e-12)
    return signal[right]+(signal[left]-signal[right])*np.asarray(factor,float)


def area(t, signal, left, right, factor=None):
    profile=signal[left:right+1]-baseline(t,signal,left,right,factor)
    return float(np.trapezoid(np.maximum(profile,0.),t[left:right+1]*60.))
