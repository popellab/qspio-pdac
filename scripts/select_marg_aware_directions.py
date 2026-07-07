"""Marginalization-aware reordering of the reparameterization eigenbasis.

The raw eigenbasis ranks directions by Fisher eigenvalue, but under sloppy-
direction MARGINALIZATION (the honest population model) recovery ANTI-correlates
with eigenvalue: high-eigenvalue near-axis directions get drowned by the prior-
width background the marginalized complement injects into every observable, while
some low-eigenvalue combination directions stay clean. This picks the inferred
set by measured recovery-under-marginalization instead — scan a candidate pool,
vary them while marginalizing the rest, measure per-direction GBM recovery from
the emulated per-target-n summaries, and reorder V so the survivors come first.

Writes figures/eigenbasis_margaware.npz (same schema as eigenbasis.npz, V columns
reordered) + prints the recovered count to use as --n-eigen-directions.
"""
import warnings; warnings.filterwarnings("ignore")
import argparse, numpy as np, lightgbm as lgb
from sklearn.metrics import r2_score
from workflows.emulator import load_emulators
from workflows.hierarchical_runner import _draw_logtheta_reparam, _per_target_n_summary, _load_eigenbasis

ap=argparse.ArgumentParser()
ap.add_argument("--eigenbasis", default="figures/eigenbasis.npz")
ap.add_argument("--emulator", default="figures/emulators.joblib")
ap.add_argument("--out", default="figures/eigenbasis_margaware.npz")
ap.add_argument("--candidates", type=int, default=40, help="top-N eigen dirs to screen")
ap.add_argument("--n-cohort", type=int, default=1500)
ap.add_argument("--n-draw", type=int, default=702)
ap.add_argument("--threshold", type=float, default=0.3, help="recovery R² to count as identifiable")
a=ap.parse_args()

emus=load_emulators(a.emulator)["emulators"]; scen=list(emus); pn=emus[scen[0]].param_names; P=len(pn)
V,su_prior,labels,_=_load_eigenbasis(a.eigenbasis, pn, P)   # keep ALL columns
d=np.load(a.eigenbasis,allow_pickle=True); op=d["operating_point"]; ev=d["eigenvalues"]
Cnd=min(a.candidates, P)
rng=np.random.default_rng(3)
# cohorts: vary candidate dirs (0..Cnd), marginalize the rest at prior spread
C=a.n_cohort; mu=np.repeat(op[None,:],C,axis=0); su=np.empty((C,P))
su[:, :Cnd]=np.exp(rng.normal(np.log(su_prior[:Cnd]),0.5,size=(C,Cnd)))
su[:, Cnd:]=np.exp(rng.normal(np.log(su_prior[Cnd:]),0.5,size=(C,P-Cnd)))
# emulate + per-target-n summaries
parts=[]; B=max(1,int(600_000//a.n_draw))
for c0 in range(0,C,B):
    mb=mu[c0:c0+B]; sb=su[c0:c0+B]; nb=len(mb)
    th=_draw_logtheta_reparam(mb,sb,V,a.n_draw,rng); lt=np.log(np.clip(th,1e-300,None))
    cols=[]
    for s in scen:
        e=emus[s]; cube=e.predict(lt,pn).reshape(nb,a.n_draw,len(e.obs_names))
        sm,_=_per_target_n_summary(cube, e.sample_size, 3, rng); cols.append(sm)
    parts.append(np.hstack(cols))
X=np.vstack(parts); Xs=np.arcsinh(X/(np.median(np.abs(X),0)+1e-9)); Su=np.log(su[:, :Cnd])
ok=np.isfinite(Xs).all(1); Xs,Su=Xs[ok],Su[ok]
p=rng.permutation(len(Xs)); te,tr=p[:400],p[400:]
rec=np.array([r2_score(Su[te,k], lgb.LGBMRegressor(n_estimators=250,num_leaves=31,learning_rate=0.05,n_jobs=-1,verbose=-1).fit(Xs[tr],Su[tr,k]).predict(Xs[te])) for k in range(Cnd)])
order=np.argsort(-rec)   # best recovery first
K=int((rec>a.threshold).sum())
print(f"marginalization-aware recovery (top {Cnd} candidates):")
for rank,k in enumerate(order[:20]):
    top=", ".join(pn[i] for i in np.argsort(-np.abs(V[:,k]))[:3])
    flag=" <= INFER" if rec[k]>a.threshold else ""
    print(f"  #{rank:02d} olddir{k:02d} rec={rec[k]:+.3f} eig={ev[k]/ev.max():.3f}  {top}{flag}")
print(f"\n{K} directions recover > {a.threshold} under marginalization "
      f"(vs raw eigenbasis top-15 that mostly don't).")
# reorder V: recovered dirs (by recovery) first, then the rest by eigenvalue
recovered=list(order[rec[order]>a.threshold]); rest=[k for k in range(P) if k not in recovered]
neworder=recovered+rest
Vn=V[:, neworder]; evn=ev[neworder]; sun=su_prior[neworder]
prov=d["provenance"].item(); prov["marg_aware_reorder"]=True; prov["n_recovered"]=K
prov["screened_candidates"]=Cnd; prov["recovery_threshold"]=a.threshold
np.savez(a.out, V=Vn, eigenvalues=evn, param_names=np.array(pn,dtype=object),
         operating_point=op, sigma_u_prior_pool=sun, provenance=np.array(prov,dtype=object))
print(f"saved reordered eigenbasis -> {a.out}  (use --n-eigen-directions {max(K,5)})")
