"""Donor H5 cell quantity and composition summaries on current object measurements."""
import json
import subprocess
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from app_states import ROOT,OUT as SHARED

OUT=SHARED.parent/"h5"
GROUPS=["ND","Aab+","T1D"]
COLORS=["#4477AA","#CC6633","#228833"]
ENDO=["beta","alpha","delta","chga_hormone_negative"]
LABELS=["β cells","α cells","δ cells","CHGA+ hormone-negative cells"]

def save(fig,stem,legend):
    for ext in ("png","pdf","svg"):
        fig.savefig(OUT/"figures"/f"{stem}.{ext}",dpi=180,bbox_inches="tight")
    plt.close(fig)
    (OUT/"figures"/f"{stem}_legend.txt").write_text(legend+"\n")

def protocol():
    OUT.mkdir(parents=True,exist_ok=True)
    states=pd.read_parquet(SHARED/"app_states.parquet")
    clusters=sorted(states.loc[states.in_composition_embedding,"leiden_0.5"].dropna().unique().astype(int).tolist())
    spec={"primary":"Donor percentage of core-complete paired endocrine objects with at least one accepted Beta cell.",
          "primary_omnibus":"Kruskal-Wallis comparing ND, Aab+ and T1D; included in ten-primary BH family.",
          "primary_pairs":"Three two-sided Wilcoxon rank-sum tests, BH across three.",
          "secondary":"Six cell composition/density measures plus each current cluster's occupancy; BH across all secondary omnibus tests and separately across all secondary pairwise tests.",
          "saved_Leiden_0.5_labels":clusters,
          "occupancy_denominator":"Each donor's acquired complete core+20 µm objects in the saved app composition embedding.",
          "quantity_denominator":"All paired core-complete objects; cell fractions require at least one named endocrine cell.",
          "rank_tests":"R exact Wilcoxon when no ties, else tie-corrected asymptotic test with continuity correction. Constant populations have p=1."}
    (OUT/"analysis_specification_before_fit.json").write_text(json.dumps(spec,indent=2)+"\n")

def stars(p):
    return "***" if p<.001 else "**" if p<.01 else "*" if p<.05 else ""

def main():
    spec=json.loads((OUT/"analysis_specification_before_fit.json").read_text())
    clusters=spec["saved_Leiden_0.5_labels"]
    for sub in ["data","figures"]:(OUT/sub).mkdir(exist_ok=True)
    d=pd.read_parquet(SHARED/"objects.parquet")
    rows=[];occupancy=[]
    for (case,g),z in d[d.core_complete].groupby(["case_id","donor_status"]):
        iso=z[z.eligible_plotted]
        endpoints={"beta_presence_percent":(100*z.beta_presence.mean(),len(z))}
        for k in ENDO:
            v=z[k+"_endocrine_fraction"]
            endpoints[k+"_endocrine_percent"]=(100*v.mean(),v.notna().sum())
        for k in ["beta","chga_hormone_negative"]:
            endpoints[k+"_density_mm2"]=(z[k+"_density_mm2"].mean(),len(z))
        for c in clusters:
            n=iso["leiden_0.5"].eq(c).sum();pct=100*n/len(iso) if len(iso) else np.nan
            endpoints[f"cluster_{c}_occupancy_percent"]=(pct,len(iso))
            occupancy.append(dict(case_id=case,donor_status=g,cluster=c,objects_in_cluster=n,eligible_objects=len(iso),occupancy_percent=pct))
        for key,(value,n) in endpoints.items():
            rows.append(dict(case_id=case,donor_status=g,endpoint=key,value=value,objects=n,family="primary" if key=="beta_presence_percent" else "secondary"))
    v=pd.DataFrame(rows)
    ck=pd.DataFrame(occupancy)
    ck.to_csv(OUT/"data/donor_cluster_occupancy.csv",index=False);v.to_csv(OUT/"data/donor_measurements.csv",index=False)
    assert np.allclose(ck.groupby("case_id").occupancy_percent.sum(),100)
    cols=["case_id","islet_id","donor_status","object_class","n_endocrine_core","n_beta_core","core_area_um2","beta_presence","beta_density_mm2"]
    d.loc[d.core_complete,cols].to_csv(OUT/"data/h5_quantity_objects.csv",index=False)
    if sys.argv[-1] != 'figures':
        subprocess.run(["Rscript",str(ROOT/"scripts/research/app_h5_20261026.R"),str(OUT)],check=True)
    om=pd.read_csv(OUT/"omnibus_tests.csv");pairs=pd.read_csv(OUT/"pairwise_tests.csv")
    row=om.loc[om.family.eq("primary")].iloc[0]
    pd.DataFrame([{"hypothesis":"H5","comparison":"Donor percentage of endocrine objects containing β cells","test":"Kruskal–Wallis","p_value":row.p_value,"n_donors":int(row.n_donors),"n_objects":int(d.core_complete.sum()),"status":"computed; categorical Beta presence"}]).to_csv(OUT/"primary_comparisons.csv",index=False)
    def measures(keys,titles,labels,stem):
        fig,axes=plt.subplots(1,len(keys),figsize=(4*len(keys),4.1),layout="constrained",squeeze=False)
        for ax,k,title,label in zip(axes[0],keys,titles,labels):
            dz=v[v.endpoint.eq(k)]
            for i,(g,c) in enumerate(zip(GROUPS,COLORS)):
                q=dz.loc[dz.donor_status.eq(g)].sort_values("case_id")
                ax.scatter(i+np.linspace(-.10,.10,len(q)),q.value,color=c,s=32)
                ax.plot([i-.19,i+.19],[q.value.median()]*2,color="#242424",lw=1.4)
            p=om.loc[om.endpoint.eq(k),"p_bh_family"].iloc[0]
            limit=max(dz.value.max(),.01)
            ax.set(xticks=range(3),xticklabels=GROUPS,title=title,ylabel=label,xlim=(-.5,2.5),ylim=(0,limit*1.33))
            if k=='beta_presence_percent':
                marked=pairs[(pairs.endpoint==k)&(pairs.p_bh_family<.05)].copy()
                marked['width']=[abs(GROUPS.index(b)-GROUPS.index(a)) for a,b in zip(marked.group_1,marked.group_2)]
                for j,r in enumerate(marked.sort_values('width').itertuples()):
                    x1,x2=GROUPS.index(r.group_1),GROUPS.index(r.group_2);y=limit*(1.035+j*.12)
                    ax.plot([x1,x1,x2,x2],[y,y+.025*limit,y+.025*limit,y],color='#202020',lw=1)
                    ax.text((x1+x2)/2,y+.025*limit,stars(r.p_bh_family),ha='center',va='bottom')
            elif stars(p):
                ax.plot([0,0,2,2],[limit*1.05,limit*1.07,limit*1.07,limit*1.05],color='#202020',lw=1)
                ax.text(1,limit*1.07,stars(p),ha='center',va='bottom')
            ax.spines[["top","right"]].set_visible(False)
        dz=v[v.endpoint.isin(keys)];dz.to_csv(OUT/"data"/f"{stem}.csv",index=False)
        stats=om[om.endpoint.isin(keys)];ps=pairs[pairs.endpoint.isin(keys)]
        legend=f"One dot is one donor (7 ND, 7 Aab+, 6 T1D). Horizontal lines mark medians. The quantity analysis includes {d.core_complete.sum():,} paired Islets and Clusters with complete cores. Presence is the percentage of a donor’s objects with at least one core β cell. Density is the donor mean of object counts divided by each object’s core area. Composition is the donor mean of object fractions among the four named endocrine cell types. In the presence panel brackets show two-sided Wilcoxon comparisons adjusted over the three pairs. In secondary panels a bracket spanning all three groups denotes an omnibus Kruskal–Wallis comparison adjusted over {len(om)-1} secondary endpoints (*<0.05, **<0.01, ***<0.001). "
        if 'beta_presence_percent' in keys:
            legend += ' '.join(f'{r.group_1} vs {r.group_2}: pairwise adjusted p={r.p_bh_family:.6g}.' for r in pairs[pairs.endpoint.eq('beta_presence_percent')].itertuples())+' '
            summary=SHARED.parent/'primary_statistics.csv'
            if summary.is_file():
                q=pd.read_csv(summary).set_index('hypothesis').loc['H5','p_bh_ten_slots']
                legend+=f'H5 omnibus BH q across ten hypotheses={q:.6g}. '
        legend+=" ".join(f"{r.endpoint}: H={r.statistic:.4g}, df=2, p={r.p_value:.6g}, family-adjusted p={r.p_bh_family:.6g}." for r in stats.itertuples())
        save(fig,stem,legend)
    measures(["beta_presence_percent","beta_density_mm2","chga_hormone_negative_density_mm2"],["Objects with β cells","β-cell density","CHGA+ hormone-negative density"],["Endocrine objects with ≥1 β cell (%)","Core β cells/mm²","Core CHGA+ hormone-negative cells/mm²"],"cell_quantity")
    measures([k+"_endocrine_percent" for k in ENDO],LABELS,["Share of core endocrine cells (%)"]*4,"endocrine_composition")
    g=ck.assign(order=ck.donor_status.map(dict(zip(GROUPS,range(3))))).sort_values(["order","case_id"])
    heat=g.pivot(index="case_id",columns="cluster",values="occupancy_percent").loc[g.case_id.drop_duplicates()]
    fig,ax=plt.subplots(figsize=(8,7),layout="constrained")
    im=ax.imshow(heat,aspect="auto",vmin=0,cmap="viridis");fig.colorbar(im,label="Eligible objects in cluster (%)")
    names=g.drop_duplicates("case_id").set_index("case_id").donor_status
    ax.set(xticks=range(len(clusters)),xticklabels=clusters,yticks=range(len(heat)),yticklabels=[f"{names[x]}  {x}" for x in heat.index],xlabel="App composition cluster (Leiden 0.5)",ylabel="Donor",title="Endocrine-object composition by donor")
    save(fig,"cluster_occupancy","Each row is one donor. Color gives the percentage of that donor’s eligible embedded objects assigned to each saved composition cluster. Percentages sum to 100 within donor. Current family-adjusted omnibus and pairwise statistics are in omnibus_tests.csv and pairwise_tests.csv.")
    cols=4; nrows=(len(clusters)+cols-1)//cols
    fig,axes=plt.subplots(nrows,cols,figsize=(12,2.9*nrows),layout="constrained",sharey=True)
    for ax,c in zip(axes.flat,clusters):
        z=ck[ck.cluster.eq(c)]
        for i,(group,color) in enumerate(zip(GROUPS,COLORS)):
            group_values=z.loc[z.donor_status.eq(group)].sort_values("case_id").occupancy_percent
            ax.scatter(i+np.linspace(-.1,.1,len(group_values)),group_values,color=color,s=26)
            ax.plot([i-.19,i+.19],[group_values.median()]*2,color="#242424",lw=1.4)
        p=om.loc[om.endpoint.eq(f"cluster_{c}_occupancy_percent"),"p_bh_family"].iloc[0]
        ax.set(title=f"Cluster {c}",xticks=range(3),xticklabels=GROUPS,xlim=(-.5,2.5),ylim=(-4,112))
        ax.text(.5,.95,stars(p),transform=ax.transAxes,ha="center",va="top")
        ax.spines[["top","right"]].set_visible(False)
    for ax in list(axes.flat)[len(clusters):]:ax.set_visible(False)
    fig.supylabel("Donor’s eligible endocrine objects in cluster (%)")
    save(fig,"cluster_occupancy_disease","Each dot is one donor (7 ND, 7 Aab+, 6 T1D), and bars show the medians. Percentages are the donor’s counts in each saved Leiden 0.5 cluster divided by their core- and 20 µm-complete embedded object count. Asterisks mark Kruskal–Wallis p-values adjusted over all H5 secondary endpoints (*<0.05, **<0.01, ***<0.001). Exact tests and denominators are provided in the tables.")
    sources={"cell_quantity":"cell_quantity.csv","endocrine_composition":"endocrine_composition.csv","cluster_occupancy":"donor_cluster_occupancy.csv","cluster_occupancy_disease":"donor_cluster_occupancy.csv"}
    pd.DataFrame([dict(stem=k,png=f"h5/figures/{k}.png",legend=f"h5/figures/{k}_legend.txt",source_csv=";".join([f"h5/data/{v}","h5/omnibus_tests.csv","h5/pairwise_tests.csv"])) for k,v in sources.items()]).to_csv(OUT/"figure_manifest.csv",index=False)
if __name__=="__main__":
    protocol() if sys.argv[-1]=="protocol" else main()
