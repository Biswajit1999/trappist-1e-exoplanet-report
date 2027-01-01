#!/usr/bin/env python3
"""Global window scan of retained JWST spectral data.
Dependencies: numpy, scipy, matplotlib. Run from repository root:
  python research/spectral_window_scan.py
Writes JSON and SVG to research/window-scan/.
"""
from pathlib import Path
import hashlib, json, io
import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
SOURCE="data/trappist1e_decontaminated_spectrum.txt"
BLOB="04d54160bbd4a7e284f108a8867738e3c5ab20b2"
TARGET="TRAPPIST-1 e"
REFERENCE="Espinoza et al. (2025), https://doi.org/10.3847/2041-8213/adf42e; Zenodo 16125662"
BOUNDARY="Combined stellar-contamination-corrected deviation spectrum; the unknown covariance and stellar-correction uncertainty are not recovered."
N_CAL, N_TEST=20000,10000
SEED=20270102
RHOS=(0., .3, .6)
WIDTHS=(2,3,4,5,6)
raw=(ROOT/SOURCE).read_bytes()
assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()==BLOB
lines=raw.decode("utf-8-sig").splitlines()
lines=lines[0:]
a=np.loadtxt(io.StringIO("\n".join(lines)),ndmin=2)[0:]
w=a[:,0]
assert np.all(np.diff(w)>0) and np.isfinite(a).all()
n=len(w)
windows=[(i,i+k) for k in WIDTHS for i in range(n-k+1)]
H=np.array([[(i<=j<e) for j in range(n)] for i,e in windows],float).T
assert H.shape==(n,len(windows))
primary=len([[1,2]])-2 if len([[1,2]])==4 else 0
rng=np.random.default_rng(SEED)

def run_one(y,s,leaf):
    out=[]
    assert np.all(s>0)
    for rho in RHOS:
        # AR(1) correlation in *bin index*, not a measured physical covariance.
        C=s[:,None]*s[None,:]*rho**np.abs(np.arange(n)[:,None]-np.arange(n)[None,:])
        L=np.linalg.cholesky(C)
        q=solve_triangular(L,np.ones(n),lower=True)
        q/=np.linalg.norm(q)
        hw=solve_triangular(L,H,lower=True)
        hw-=q[:,None]*(q@hw)[None,:]
        scale=np.linalg.norm(hw,axis=0)
        U=hw/scale[None,:]
        assert np.allclose(q@U,0,atol=1e-10) and np.allclose(np.linalg.norm(U,axis=0),1)
        yw=solve_triangular(L,y,lower=True)
        z=U.T@yw
        k=int(np.argmax(np.abs(z)))
        cal=rng.standard_normal((N_CAL,n))@U
        mx=np.max(np.abs(cal),axis=1)
        threshold=float(np.quantile(mx,.95,method="higher"))
        test=rng.standard_normal((N_TEST,n))@U
        test_max=np.max(np.abs(test),axis=1)
        fpr=float(np.mean(test_max>threshold))
        if not .035<fpr<.065:
            raise RuntimeError(f"Independent calibration check out of expected range: {fpr}")
        # Fixed central four-bin injection, not selected from the observed peak.
        inject_i=(n-4)//2
        j=windows.index((inject_i,inject_i+4))
        powers={}
        for snr in (2.,3.,4.,5.):
            shifted=test+snr*(U[:,j]@U)[None,:]
            powers[str(int(snr))]=float(np.mean(np.max(np.abs(shifted),axis=1)>threshold))
        p=(1+np.sum(mx>=abs(z[k])))/(N_CAL+1)
        i,e=windows[k]
        local=float(2*norm.sf(abs(z[k])))
        out.append({"leaf":leaf,"rho":rho,"global_p":float(p),"local_p_unadjusted":local,
                    "max_abs_z":float(abs(z[k])),"signed_z":float(z[k]),
                    "peak_window_bins":[i,e-1],"peak_window_centres_um":[float(w[i]),float(w[e-1])],
                    "amplitude_ppm":float(z[k]/scale[k]),"amplitude_se_ppm":float(1/scale[k]),
                    "null95_max_z":threshold,"independent_null_fpr":fpr,
                    "central_four_bin_injected_power":powers})
    return out

series=[]
for k,(yi,si) in enumerate([[1,2]]):
    y=a[:,yi]*1
    s=a[:,si]*1
    series.append((y,s))
results=[r for k,(y,s) in enumerate(series) for r in run_one(y,s,k+1)]
out=ROOT/"research/window-scan"
out.mkdir(parents=True,exist_ok=True)
record={"target":TARGET,"reference":REFERENCE,"source":SOURCE,"source_git_blob":BLOB,
        "source_sha256":hashlib.sha256(raw).hexdigest(),"date":"2027-01-02","n_bins":n,
        "n_windows":len(windows),"window_widths_bins":list(WIDTHS),"rho_grid":list(RHOS),
        "n_calibration":N_CAL,"n_independent_null_validation":N_TEST,"seed":SEED,
        "numpy_version":np.__version__,"boundary":BOUNDARY,
        "method":"Two-sided maximum absolute profiled GLS top-hat z across contiguous 2–6 bin windows; constant offset fitted for every template; independent Gaussian null simulations for each assumed AR(1) covariance; no measurement of covariance, no molecular assignment.",
        "results":results}
(out/"results.json").write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"svg.fonttype":"none"})
fig,(ax,bx)=plt.subplots(2,1,figsize=(8,6.6),gridspec_kw={"height_ratios":[1.45,1]},layout="constrained")
colors=("#1b5273","#b85728","#48845f","#805998")
for k,(y,s) in enumerate(series):
    avg=np.average(y,weights=1/s**2)
    ax.errorbar(w,y-avg,yerr=s,fmt="o",ms=3,capsize=1.5,lw=.75,color=colors[k],alpha=.85,label=f"Leaf {k+1}" if len(series)>1 else "Released spectrum")
r0=next(r for r in results if r["leaf"]==primary+1 and r["rho"]==0)
i,e=r0["peak_window_bins"]
ax.axvspan(w[i],w[e],color="#bd8320",alpha=.20,label="Largest diagonal-error window (centres)")
ax.axhline(0,color=".35",lw=.8,ls="--")
ax.set_ylabel("Depth minus weighted mean (ppm)")
ax.set_xlabel("Wavelength (µm)")
ax.legend(fontsize=8,loc="best")
for k in range(len(series)):
    rr=[r for r in results if r["leaf"]==k+1]
    bx.plot([r["rho"] for r in rr],[r["global_p"] for r in rr],"o-",color=colors[k],label=f"Leaf {k+1}" if len(series)>1 else "Global scan p")
bx.axhline(.05,color=".3",ls="--",lw=1,label="Conditional 5% threshold")
bx.set_yscale("log");bx.set_ylim(1/(N_CAL+1)/1.4,1.15)
bx.set_xticks(RHOS);bx.set_xlabel("Assumed adjacent-bin correlation ρ")
bx.set_ylabel("Conditional global p")
bx.legend(fontsize=8,loc="best")
fig.suptitle(f"{TARGET} | search-calibrated spectral window test",fontweight="bold")
fig.savefig(out/"window_scan.svg",metadata={"Date":"2027-01-02","Creator":"Matplotlib; Biswajit Jana research repository"})
print(json.dumps(record,ensure_ascii=False))
