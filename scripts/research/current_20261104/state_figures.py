"""App composition and pseudotime figures. Each panel displays one measurement."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from app_states import OUT as SHARED

RUN=SHARED.parent
GROUPS=["ND","Aab+","T1D"]
COLORS=["#4477AA","#CC6633","#228833"]
MANIFEST=[]
def save(fig,stem,title,paths,legend):
    figures=SHARED/"figures";figures.mkdir(exist_ok=True)
    for ext in ("pdf","png","svg"):
        fig.savefig(figures/f"{stem}.{ext}",dpi=180,bbox_inches="tight")
    plt.close(fig)
    leg=figures/f"{stem}_legend.txt";leg.write_text(legend+"\n")
    MANIFEST.append(dict(stem=stem,title=title,png=f"shared/figures/{stem}.png",source_csv=";".join(str(p.relative_to(RUN)) for p in paths),legend=str(leg.relative_to(RUN))))

def overview(objects):
    q=objects.loc[objects.eligible_plotted].copy()
    cl=sorted(objects["leiden_0.5"].dropna().unique())
    fig,axes=plt.subplots(1,3,figsize=(13.5,4.1),layout="constrained")
    for g,color in zip(GROUPS,COLORS):
        d=q[q.donor_status.eq(g)]
        axes[0].scatter(d.umap_1,d.umap_2,s=7,alpha=.7,color=color,label=g)
    axes[0].legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.17),ncol=3)
    palette=plt.get_cmap("tab20")
    for i,k in enumerate(cl):
        d=q[q["leiden_0.5"].eq(k)]
        axes[1].scatter(d.umap_1,d.umap_2,s=7,color=palette((i*2)%20 if i<10 else 1),label=str(k))
    axes[1].legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.17),ncol=6,fontsize=7)
    sc=axes[2].scatter(q.umap_1,q.umap_2,c=q.pt_rank,cmap="viridis",vmin=0,vmax=1,s=7)
    fig.colorbar(sc,ax=axes[2],label="App pseudotime rank",shrink=.8)
    for ax,title in zip(axes,["Disease group","Endocrine composition cluster","Core–peri pseudotime"]):
        ax.set(xlabel="UMAP 1",ylabel="UMAP 2",title=title,aspect="equal")
    path=SHARED/"data/composition_map.csv"
    q[["case_id","donor_status","islet_id","umap_1","umap_2","leiden_0.5","pt_rank"]].to_csv(path,index=False)
    save(fig,"composition_map","Endocrine objects in the app composition map",[path],f"Each point is one endocrine object ({len(q):,} objects from {q.case_id.nunique()} donors), with a complete core and 20 µm peri region and a saved composition UMAP. The middle panel uses the saved Leiden 0.5 classes. Pseudotime is the rank within all finite objects in the app trajectory cohort.")

def profiles(q,stem,features):
    state=q[q.core_complete&q.neighborhood_complete_20].copy()
    pt=state[state.pt_rank.notna()].copy()
    pt["bin"]=np.minimum((20*pt.pt_rank).astype(int),19);pt["mid"]=(pt["bin"]+.5)/20
    cl=state[state.in_composition_embedding].copy()
    rows=[];heat_rows=[];donor_pt=[]
    fig,axes=plt.subplots(len(features),2,figsize=(11,3.1*len(features)),squeeze=False,layout="constrained")
    clusters=sorted(pd.read_parquet(SHARED/"app_states.parquet")["leiden_0.5"].dropna().unique())
    for (field,label),(ax,hax) in zip(features,axes):
        prog=pt.groupby(["donor_status","mid"])[field].agg(["mean","count"]).reset_index()
        rows.append(prog.assign(feature=field))
        donor_pt.append(pt.groupby(["case_id","donor_status","mid"])[field].agg(["mean","count"]).reset_index().assign(feature=field))
        means=cl.groupby(["case_id","donor_status","leiden_0.5"])[field].agg(["mean","count"]).reset_index()
        heat_rows.append(means.assign(feature=field))
        for g,c in zip(GROUPS,COLORS):
            vals=prog[prog.donor_status.eq(g)].set_index("mid")["mean"].reindex((np.arange(20)+.5)/20)
            ax.plot(vals.index,vals.values,"o-",color=c,lw=1.3,ms=3,label=g)
        ax.set(xlabel="App pseudotime rank",ylabel=label,xlim=(0,1));ax.legend(frameon=False,ncol=3,fontsize=8)
        matrix=means.groupby(["donor_status","leiden_0.5"])["mean"].mean().unstack().reindex(index=GROUPS,columns=clusters)
        cmap=plt.get_cmap("viridis").copy();cmap.set_bad("#eeeeee")
        im=hax.imshow(matrix,cmap=cmap,aspect="auto")
        hax.set(xlabel="App composition cluster (Leiden 0.5)",yticks=range(3),yticklabels=GROUPS,xticks=range(len(clusters)),xticklabels=clusters,title=label)
        fig.colorbar(im,ax=hax,shrink=.8)
    paths=[SHARED/"data"/f"{stem}_{suffix}.csv" for suffix in ["objects","pseudotime","donor_pseudotime","donor_clusters"]]
    state[["islet_id","case_id","donor_status","leiden_0.5","pt_rank","in_composition_embedding",*[c for c,l in features]]].to_csv(paths[0],index=False)
    for tables,p in zip([rows,donor_pt,heat_rows],paths[1:]):pd.concat(tables,ignore_index=True).to_csv(p,index=False)
    save(fig,stem," and ".join(l for f,l in features),paths,f"Lines display arithmetic object means across 20 fixed rank bins of app pseudotime ({len(pt):,} objects, {pt.case_id.nunique()} donors). Heatmap colors show equal-donor means within the saved cluster and disease group ({len(cl):,} objects, {cl.case_id.nunique()} donors). An empty cluster group is gray and an empty rank bin is omitted. Underlying objects belong to this hypothesis cohort with complete core and 20 µm acquisition support. Pseudotime and cluster indexing were determined before plotting these features.")

def main():
    (SHARED/"data").mkdir(exist_ok=True)
    obj=pd.read_parquet(SHARED/"objects.parquet")
    overview(obj)
    base=RUN/"h1_h4/data"
    data=[
        ("h1",pd.read_parquet(base/"h1_analysis_objects.parquet"),[("immune_localization_fraction","Core fraction of nearby immune cells"),("beta_density_mm2","Core β-cell density (cells/mm²)")]),
        ("h2",pd.read_parquet(base/"h2_analysis_objects.parquet"),[("coliv_coverage_2um","Nonvascular ColIV boundary fraction"),("core_density","Core immune-cell density (cells/mm²)")]),
        ("h3",pd.read_parquet(base/"h3_analysis_objects.parquet").query("width_um == 10"),[("near_density_mm2","Near-crossing immune cells/mm²"),("reference_density_mm2","Reference-band immune cells/mm²")]),
        ("h4",pd.read_parquet(base/"h4_analysis_objects.parquet").query("variant == 'primary'"),[("myeloid_fraction","Macrophage fraction of LGALS3+ source cells"),("beta_density_mm2","Core β-cell density (cells/mm²)")]),
        ("h5",obj[obj.core_complete],[("beta_endocrine_fraction","β-cell fraction of endocrine cells"),("chga_hormone_negative_density_mm2","CHGA+ hormone-negative cells/mm²")])]
    base=RUN/"h6_h8/data"
    data.extend([
        ("h6",pd.read_parquet(base/"h6_graph_objects.parquet").query("eligible == True"),[("excess_percentage_points","Excess β–α/δ adjacency (percentage points)"),("beta_density_mm2","Core β-cell density (cells/mm²)")]),
        ("h7",pd.read_parquet(base/"h7_geometry_objects.parquet").query("eligible == True").dropna(subset=["nerve_near_cd31_20um"]),[("nerve_near_cd31_20um","Nerve fraction within 20 µm of capillary"),("beta_density_mm2","Core β-cell density (cells/mm²)")]),
        ("h8",pd.read_parquet(base/"h8_full_object_census.parquet").query("density_eligible == True"),[("small_beta_cluster_observed_density_mm2","Local small β-bearing clusters/mm²"),("immune_cells_density_mm2","Local immune cells/mm²")])])
    for key,d,features in data:
        q=d[["islet_id",*[f for f,l in features]]]
        assert q.islet_id.is_unique,key
        shared=["islet_id","case_id","donor_status","core_complete","neighborhood_complete_20","pt_rank","leiden_0.5","in_composition_embedding"]
        q=q.merge(obj[shared],on="islet_id",validate="one_to_one")
        profiles(q,key+"_app_profiles",features)
    pd.DataFrame(MANIFEST).to_csv(SHARED/"figure_manifest.csv",index=False)
if __name__=="__main__":
    main()
