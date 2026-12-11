"""Build corrected GaugeRNA figures and source data after reproduce_seqc_panels.R."""
import argparse
import gc
import platform
import time
import tracemalloc
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from scipy.stats import rankdata

P = "#D55E00"
G = "#00856A"
B = "#0072B2"
METHOD = {"raw": "Raw logFC", "ratio": "Median-of-ratios", "Gamma": "Γ"}
C = {"raw": P, "ratio": G, "Gamma": B}


def save(fig, output, name, vector=False):
    fig.savefig(output/f"{name}.png",dpi=350,facecolor="white")
    if vector:
        fig.savefig(output/f"{name}.pdf",facecolor="white")
    plt.close(fig)


def seqc_panels(data, output):
    variance = pd.read_csv(data/"Figure_2A_source_data.csv")
    offsets = pd.read_csv(data/"Figure_2B_source_data.csv")
    ranks = pd.read_csv(data/"Supplementary_Figure_1_source_data.csv")
    methods = {
        "raw": "Raw logFC", "DESeq2": "DESeq2", "edgeR": "edgeR/TMM",
        "UQ": "Upper quartile", "RUVg": "RUVg", "EDASeq": "EDASeq", "Gamma": "Γ",
    }
    values = pd.read_csv("revision/results/s456f_seqc_ablation_arms.csv")
    values = values.query("arm == 'iv'").set_index("method").loc[list(methods)].GIS_mean
    fig, axes = plt.subplots(2,2,figsize=(8.6,7.0),layout="constrained")
    a,b,c,d = axes.flat
    a.barh(range(3),variance.percent,color=[G,B,"#7A8793"])
    for i,v in enumerate(variance.percent):
        a.text(v+1.1,i,f"{v:.2f}%",va="center",fontsize=9)
    a.set_yticks(range(3),["Gene","Sample","Residual"])
    a.invert_yaxis()
    a.set(xlim=(0,90),xlabel="Share of total sum of squares (%)")
    a.set_title("A  Variance decomposition",loc="left",weight="bold")
    b.hist(offsets.sample_offset,bins=15,color="#BCD7E8",edgecolor=B,linewidth=.65)
    b.axvline(0,ls="--",color=".25",lw=.9,label="Zero offset")
    b.legend(frameon=False,fontsize=8)
    b.set(xlabel="Sample offset (natural log scale)",ylabel="Number of libraries")
    b.set_title("B  SEQC sample offsets (n = 160)",loc="left",weight="bold")
    c.barh(range(7),values,color=[P,G,G,G,G,G,B])
    for i,v in enumerate(values):
        c.text(v+.55,i,f"{v:.2f}",va="center",fontsize=8)
    labels = [f"{method} (L{layer})" for method,layer in zip(methods.values(),[1,2,2,2,2,2,3])]
    c.set_yticks(range(7),labels)
    c.invert_yaxis()
    c.set(xlim=(0,44),xlabel="Mean rank SD (GIS)")
    c.set_title("C  SEQC arm (iv) across methods",loc="left",weight="bold")
    d.plot([1,300],[1,300],"--",color=".35",lw=.6)
    for nm in ["raw","Gamma"]:
        k=ranks[ranks.method.eq(nm)]
        d.scatter(k.draw_1,k.draw_2,s=9,alpha=.76,color=C[nm],label=METHOD[nm],edgecolors="none")
    d.set(xlabel="Rank in draw 1",ylabel="Rank in draw 2")
    d.legend(frameon=False,fontsize=8)
    d.set_title("D  Ranks under additive shifts",loc="left",weight="bold")
    save(fig,output,"Figure_2",vector=True)

    fig,axs=plt.subplots(2,4,figsize=(9,5.0),layout="constrained")
    for i,(name,label) in enumerate(methods.items()):
        ax=axs.flat[i]
        k=ranks[ranks.method.eq(name)]
        assert len(k)==300 and k[["draw_1","draw_2"]].apply(lambda x:x.between(1,300).all()).all()
        ax.plot([1,300],[1,300],"--",color=".4",lw=.6)
        ax.scatter(k.draw_1,k.draw_2,c=C.get(name,G),s=6,alpha=.62,edgecolors="none")
        ax.set(xlim=(0,305),ylim=(0,305),xticks=[0,100,200,300],yticks=[0,100,200,300],title=label)
    axs.flat[-1].axis("off")
    fig.supxlabel("Rank in draw 1",fontsize=9)
    fig.supylabel("Rank in draw 2",fontsize=9)
    save(fig,output,"Supplementary_Figure_1")

    s5=pd.read_csv(data/"Supplementary_Figure_5A_source_data.csv")
    tau=pd.read_csv(data/"Supplementary_Figure_5B_source_data.csv")
    fig,(a,b)=plt.subplots(1,2,figsize=(8.5,3.3),layout="constrained")
    xpos=np.arange(2)
    for i,(nm,label) in enumerate(METHOD.items()):
        a.bar(xpos+(i-1)*.23,s5[s5.method.eq(nm)].GIS,width=.22,color=C[nm],label=label)
    a.set_xticks(xpos,s5.flowcell.unique())
    a.set(xlabel="BGI flow cell",ylabel="Mean rank SD (GIS)",ylim=(0,33))
    a.legend(frameon=False,fontsize=8,loc="upper right")
    a.set_title("A  Within-flow-cell GIS",loc="left",weight="bold")
    b.bar(tau.method.map(METHOD),tau.Kendall_tau,color=tau.method.map(C))
    for i,v in enumerate(tau.Kendall_tau):
        b.text(i,v+.025,f"{v:.2f}",ha="center",fontsize=8)
    b.set(ylabel="Kendall τ-b",ylim=(0,1.02))
    b.set_title("B  Baseline agreement across flow cells",loc="left",weight="bold")
    save(fig,output,"Supplementary_Figure_5")

    lfc=pd.read_csv(data/"Supplementary_Figure_10_source_data.csv")
    vmin,vmax=lfc[["before","after"]].to_numpy().min(),lfc[["before","after"]].to_numpy().max()
    fig,axs=plt.subplots(1,3,figsize=(8.7,3.1),layout="constrained")
    for i,(ax,name,label) in enumerate(zip(axs,["raw","Gamma","CLR"],["Raw logFC","Γ","CLR-centred logFC"])):
        z=lfc[lfc.method.eq(name)]
        ax.plot([vmin,vmax],[vmin,vmax],"--",color=".3",lw=.7)
        ax.scatter(z.before,z.after,s=7,color=[P,B,G][i],alpha=.65,edgecolors="none")
        ax.set(xlim=(vmin-.15,vmax+.15),ylim=(vmin-.15,vmax+.15))
        ax.set_title(f"{'ABC'[i]}  {label}",loc="left",weight="bold")
    fig.supxlabel("Contrast before the shift",fontsize=9)
    fig.supylabel("Contrast after the shift",fontsize=9)
    save(fig,output,"Supplementary_Figure_10")


def single_cell(data,output):
    src=Path("data_acquisition/raw_data/GSE77288")
    counts=pd.read_csv(src/"molecules-filter.txt",sep="\t",index_col=0)
    ann=pd.read_csv(src/"annotation-filter.txt",sep="\t").set_index("sample_id")
    assert counts.shape==(13106,564)
    cells=set(counts.columns)
    assert cells==set(ann.index)
    qc=pd.DataFrame({"molecules":counts.sum(axis=0),"detected_genes":counts.gt(0).sum(axis=0),
                     "zero_fraction":counts.eq(0).mean(axis=0)}).reset_index(drop=True)
    qc.to_csv(data/"Supplementary_Figure_11_source_data.csv",index=False)
    fig,axs=plt.subplots(2,2,figsize=(8.4,5.65),layout="constrained")
    for i,(ax,col,title,xlabel) in enumerate(zip(axs.flat,["molecules","detected_genes","zero_fraction"],
                   ["Library size","Detected genes","Zero-count fraction"],["Molecules per cell","Detected genes per cell","Fraction of genes"])):
        ax.hist(qc[col],bins=20,color="#BDD9E7",edgecolor=B,linewidth=.6)
        ax.set(xlabel=xlabel,ylabel="Cells")
        ax.set_title(f"{'ABC'[i]}  GSE77288 {title.lower()}",loc="left",weight="bold")
    d=axs.flat[-1]
    d.set_axis_off()
    d.set_title("D  GSE96583 paired design",loc="left",weight="bold")
    d.text(.5,.72,"Eight donors",ha="center",fontsize=11,weight="bold",transform=d.transAxes)
    d.annotate("",xy=(.25,.52),xytext=(.46,.68),xycoords="axes fraction",arrowprops={"arrowstyle":"->","color":".45"})
    d.annotate("",xy=(.75,.52),xytext=(.54,.68),xycoords="axes fraction",arrowprops={"arrowstyle":"->","color":".45"})
    d.text(.24,.43,"Control\n8 profiles",ha="center",va="center",transform=d.transAxes)
    d.text(.76,.43,"IFN-β\n8 profiles",ha="center",va="center",transform=d.transAxes)
    d.text(.5,.13,"Sum counts by donor and condition",ha="center",fontsize=9,transform=d.transAxes)
    save(fig,output,"Supplementary_Figure_11")

    reads=pd.read_csv(src/"reads.txt",sep="\t",index_col=0)
    ercc=reads[reads.index.str.contains("ERCC")]
    c_a=[x for x in counts.columns if x.startswith("NA19098.")]
    c_b=[x for x in counts.columns if x.startswith("NA19101.")]
    both=c_a+c_b
    assert len(both)==343 and set(both).issubset(ercc.columns)
    n_counts=counts[both]
    n_counts=n_counts.loc[n_counts.gt(0).sum(axis=1).ge(10)]
    endog=np.log1p(n_counts[c_b]).mean(axis=1)-np.log1p(n_counts[c_a]).mean(axis=1)
    z=np.log1p(ercc[both])
    probe=z[c_b].mean(axis=1)-z[c_a].mean(axis=1)
    assert len(endog)==13099 and round(float(endog.median()),3)==-.114
    assert round(float(probe.median()),3)==.003
    measures=pd.concat([pd.DataFrame({"target":"ERCC","contrast":probe.to_numpy()}),
                        pd.DataFrame({"target":"Endogenous","contrast":endog.to_numpy()})])
    measures.to_csv(data/"Supplementary_Figure_12_source_data.csv",index=False)
    fig,axs=plt.subplots(1,2,figsize=(8.0,3.4),layout="constrained")
    for i,(ax,target,v,color,n) in enumerate(zip(axs,["ERCC","Endogenous"],[probe,endog],[G,B],[len(probe),len(endog)])):
        ax.hist(v,bins=21 if i==0 else 48,color=color,alpha=.65,edgecolor="white")
        median=float(v.median())
        label=f"Median {median:+.3f}"
        ax.axvline(median,color=".15",ls="--",label=label)
        ax.legend(frameon=False,fontsize=8)
        ax.set(xlabel="NA19101 − NA19098 log contrast",ylabel="Features")
        ax.set_title(f"{'AB'[i]}  {target} (n = {n:,})",loc="left",weight="bold")
    save(fig,output,"Supplementary_Figure_12")
    print(f"QC {len(qc)} cells; ERCC/endogenous offsets {probe.median():.8f}, {endog.median():.8f}")


def workflow(output):
    fig,ax=plt.subplots(figsize=(8.4,2.55),layout="constrained")
    ax.set(xlim=(0,1),ylim=(0,1))
    ax.set_axis_off()
    text=["Counts and\nsample design","Log-count\nrepresentation","Perturbations and\nnormalization","Per-gene ranks\nand GIS summaries"]
    for i, label in enumerate(text):
        x=.025+i*.246
        box=FancyBboxPatch((x,.36),.205,.32,boxstyle="round,pad=0.012",
                           facecolor=["#EDF4F7","#EAF5EE","#FFF3E7","#EAF2FA"][i],
                           edgecolor=["#546572",G,P,B][i],linewidth=1.2)
        ax.add_patch(box)
        ax.text(x+.1025,.52,label,ha="center",va="center",fontsize=10)
        if i:
            ax.annotate("",xy=(x-.013,.52),xytext=(x-.028,.52),arrowprops={"arrowstyle":"->","color":".35"})
    ax.text(.5,.21,"The GaugeRNA package includes tests, a vignette and a Docker build recipe.",
            ha="center",va="center",fontsize=9)
    save(fig,output,"Supplementary_Figure_16")


def gis_benchmark(counts,draws,method):
    z=np.log1p(counts)
    top=np.argsort(-z.std(axis=1,ddof=1),kind="stable")[:300]
    ranks=np.empty((draws.shape[1],len(top)))
    for j,a in enumerate(draws.T):
        shifted=z+a
        contrast=shifted[:,:50].mean(1)-shifted[:,50:].mean(1)
        if method=="Gamma":
            contrast=np.round(contrast-np.median(contrast),12)
        elif method=="ratio":
            k=np.maximum(np.rint(np.expm1(shifted)),0)
            zp=np.log1p(k)
            sf=np.exp(np.median(zp-zp.mean(1,keepdims=True),axis=0))
            zz=np.log1p(k/sf)
            contrast=zz[:,:50].mean(1)-zz[:,50:].mean(1)
        else:
            contrast=np.round(contrast,12)
        ranks[j]=rankdata(-np.abs(contrast[top]),method="average")
    return ranks.std(axis=0,ddof=1).mean()


def benchmark(data,output):
    matrix=np.loadtxt(data/"benchmark_counts.tsv")
    draws=np.loadtxt(data/"benchmark_draws.tsv")
    reps=[]
    for n in [500,1000,2500,5000,10000,20000]:
        for method in METHOD:
            counts=matrix[:n]
            gis_benchmark(counts,draws,method)
            for rep in range(3):
                gc.collect()
                start=time.perf_counter()
                gis=gis_benchmark(counts,draws,method)
                elapsed=time.perf_counter()-start
                tracemalloc.start()
                try:
                    mem_gis=gis_benchmark(counts,draws,method)
                    _,peak=tracemalloc.get_traced_memory()
                finally:
                    tracemalloc.stop()
                assert np.isclose(gis,mem_gis)
                reps.append(dict(genes=n,libraries=counts.shape[1],method=method,
                                 replicate=rep+1,elapsed_seconds=elapsed,
                                 peak_traced_MiB=peak/2**20,GIS=gis))
    df=pd.DataFrame(reps)
    df.to_csv(data/"Supplementary_Figure_17_source_data.csv",index=False)
    with (data/"Supplementary_Figure_17_environment.txt").open("w",encoding="utf8") as f:
        print(platform.platform(), file=f)
        print("Python",platform.python_version(),"NumPy",np.__version__,file=f)
        print("Measurement excludes data loading and uses separate timed and traced calls.",file=f)
    fig,axs=plt.subplots(1,2,figsize=(8.4,3.3),layout="constrained")
    summary=df.groupby(["genes","method"],as_index=False).median(numeric_only=True)
    for i,(ax,key,title,lab) in enumerate(zip(axs,["elapsed_seconds","peak_traced_MiB"],
                                  ["Elapsed time","Peak traced allocations"],["Seconds","MiB"])):
        for method,label in METHOD.items():
            sub=summary[summary.method.eq(method)]
            ax.plot(sub.genes,sub[key],"o-",color=C[method],label=label,lw=1.4,ms=4)
        ax.set(xscale="log",yscale="log",xlabel="Genes (100 libraries)",ylabel=lab)
        ax.set_title(f"{'AB'[i]}  {title}",loc="left",weight="bold")
    axs[0].legend(frameon=False,fontsize=7)
    save(fig,output,"Supplementary_Figure_17")


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--data",type=Path,required=True)
    arg.add_argument("--figures",type=Path,required=True)
    opts=arg.parse_args()
    opts.figures.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                         "pdf.fonttype":42})
    seqc_panels(opts.data,opts.figures)
    single_cell(opts.data,opts.figures)
    workflow(opts.figures)
    benchmark(opts.data,opts.figures)

