"""Descriptive paired-visit shape contrasts on fixed, exactly matched bins."""
from pathlib import Path
import hashlib
import itertools
import json
import csv
import re
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "data" / "pipeline_visits"
VISITS = ("001", "002", "003", "104")
PIPELINES = ("Canas", "Espinoza", "Grant", "Gressier", "Long", "Stevenson")
DIGEST = "4d268a522a7ef44f946754f658d68a99ce515c30281ebc5b59d7bbbb01116fdc"

def load(source=SOURCE):
    digest = hashlib.sha256()
    files = sorted(source.glob("JWST_PRISM_*.txt"))
    spectra = {}
    for f in files:
        raw = f.read_text(encoding="utf-8").encode("utf-8")
        digest.update(f.name.encode() + b"\0" + raw)
        p, v = re.fullmatch(r"JWST_PRISM_([A-Za-z]+)(\d{3})\.txt", f.name).groups()
        a = np.loadtxt(f, ndmin=2)
        if a.shape[1] != 5:
            raise ValueError(f"Unexpected columns: {f}")
        a = a[np.isfinite(a).all(axis=1) & (a[:, 1:3] > 0).all(axis=1) & (a[:, 4] > 0)]
        if len(set(map(tuple, a[:, :3]))) != len(a):
            raise ValueError(f"Duplicate bins: {f}")
        spectra[p, v] = {tuple(r[:3]): r[3:] for r in a}
    if digest.hexdigest() != DIGEST or set(spectra) != set(itertools.product(PIPELINES, VISITS)):
        raise ValueError("Source identity or expected file set mismatch")
    keys = sorted(set.intersection(*(set(t) for t in spectra.values())))
    bins = np.asarray(keys)
    arr = np.array([[ [spectra[p,v][k] for k in keys] for v in VISITS] for p in PIPELINES])
    return bins, arr[...,0], arr[...,1]

def center_rms(delta, w):
    w = np.broadcast_to(w, delta.shape)
    offset = np.sum(w * delta, axis=-1) / np.sum(w, axis=-1)
    centered = delta - offset[...,None]
    rms = np.sqrt(np.sum(w * centered**2, axis=-1)/np.sum(w, axis=-1))
    return offset, centered, rms

def design(bins, depth, error, lo, hi, mode):
    mask = (bins[:,0]-bins[:,1] >= lo) & (bins[:,0]+bins[:,2] <= hi)
    width = bins[mask,1:3].sum(axis=1)
    result = []
    for a,b in itertools.combinations(range(4),2):
        delta = depth[:,b,mask] - depth[:,a,mask]
        if mode == "width":
            w = width
        elif mode == "equal":
            w = np.ones_like(width)
        else:
            w = 1 / (error[:,b,mask]**2 + error[:,a,mask]**2)
        offset, centered, rms = center_rms(delta,w)
        result.append((a,b,offset,centered,rms))
    return mask,result

def save_csv(path, rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)

def main():
    bins,depth,error=load()
    mask,primary=design(bins,depth,error,0,6,"width")
    rows=[]; sensitivity=[]; shape=[]
    for lo,hi in [(0,6),(.8,5),(1,5),(1,3),(3,5)]:
        for mode in ("width","equal","inverse_variance"):
            m,rr=design(bins,depth,error,lo,hi,mode)
            for a,b,offset,c,rms in rr:
                for k,p in enumerate(PIPELINES):
                    sensitivity.append(dict(low_um=lo,high_um=hi,weight=mode,n_bins=int(m.sum()),visit_a=VISITS[a],visit_b=VISITS[b],pipeline=p,offset_ppm=round(float(offset[k]),4),shape_rms_ppm=round(float(rms[k]),4)))
    matrix=np.zeros((4,4))
    for a,b,offset,c,rms in primary:
        matrix[a,b]=matrix[b,a]=np.median(rms)
        for k,p in enumerate(PIPELINES):
            rows.append(dict(visit_a=VISITS[a],visit_b=VISITS[b],pipeline=p,offset_ppm=round(float(offset[k]),4),shape_rms_ppm=round(float(rms[k]),4)))
        for j,l in enumerate(bins[:,0]):
            shape.append(dict(visit_a=VISITS[a],visit_b=VISITS[b],wavelength_um=l,median_centered_ppm=round(float(np.median(c[:,j])),4),min_ppm=round(float(c[:,j].min()),4),max_ppm=round(float(c[:,j].max()),4)))
    save_csv(HERE/"pairwise_metrics.csv",rows)
    save_csv(HERE/"sensitivity.csv",sensitivity)
    save_csv(HERE/"shape_envelopes.csv",shape)
    summary=dict(source_sha256=DIGEST,n_common_bins=len(bins),range_um=[float(bins[0,0]),float(bins[-1,0])],independent_visits=4,reductions_per_visit=6,designs=15,primary_pair_median_rms_ppm={VISITS[a]+"-"+VISITS[b]:round(float(np.median(rms)),2) for a,b,_,_,rms in primary},primary_pair_range_ppm={VISITS[a]+"-"+VISITS[b]:[round(float(rms.min()),2),round(float(rms.max()),2)] for a,b,_,_,rms in primary})
    (HERE/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"svg.hashsalt":"trappist-visit-shape"})
    fig,axes=plt.subplots(2,3,figsize=(12,6.6),sharex=True,sharey=True,layout="constrained")
    wave=bins[:,0]
    for ax,(a,b,offset,c,rms) in zip(axes.flat,primary):
        ax.fill_between(wave,c.min(axis=0),c.max(axis=0),color="#56B4E9",alpha=.22,label="Six-reduction range")
        for v in c: ax.plot(wave,v,color="#56B4E9",alpha=.4,lw=.65)
        ax.plot(wave,np.median(c,axis=0),color="#00557F",lw=1.4,label="Reduction median")
        ax.axhline(0,color="#555555",lw=.7,ls="--")
        ax.set_title(f"{VISITS[b]} − {VISITS[a]} | median RMS {np.median(rms):.0f} ppm",fontsize=10)
        ax.set_xlabel("Wavelength (µm)")
    for ax in axes[:,0]: ax.set_ylabel("Offset-removed difference (ppm)")
    axes[0,0].legend(frameon=False,fontsize=8)
    fig.suptitle("TRAPPIST-1 e | Visit-to-visit spectral shape on 59 matched bins")
    for ext in ("png","pdf","svg"):
        fig.savefig(HERE/f"visit_shape.{ext}",dpi=300,metadata={"Date":None} if ext=="svg" else None)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(5.4,4.7),layout="constrained")
    im=ax.imshow(matrix,cmap="viridis",vmin=0)
    for i in range(4):
        for j in range(4):
            ax.text(j,i,"—" if i==j else f"{matrix[i,j]:.0f}",ha="center",va="center",color="white" if matrix[i,j] < matrix.max()*.55 else "black")
    ax.set(xticks=range(4),yticks=range(4),xticklabels=VISITS,yticklabels=VISITS,xlabel="Visit",ylabel="Visit",title="Median offset-removed pair RMS")
    fig.colorbar(im,ax=ax,label="ppm")
    for ext in ("png","pdf","svg"):
        fig.savefig(HERE/f"pair_matrix.{ext}",dpi=300,metadata={"Date":None} if ext=="svg" else None)
    plt.close(fig)

if __name__=="__main__":
    main()
