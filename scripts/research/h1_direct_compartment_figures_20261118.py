#!/usr/bin/env python3
"""Present direct compartment densities without localization ratios or slopes.

Reads the explicitly selected matched-cohort donor summaries and saved tests.
No new fitting, contrasts, thresholds, geometry, or source identity changes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/islet-direct-compartment-mpl")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

GROUPS = ["ND", "Aab+", "T1D"]
COLORS = {"ND":"#3778a8", "Aab+":"#c26736", "T1D":"#34854f"}
CLASSES = ["Islet", "EndocrineCluster"]
CLASS_LABELS = {"Islet":"Physical islets", "EndocrineCluster":"Physical endocrine clusters"}
COMPARTMENTS = ["core", "peri20", "field20_100"]
COMPARTMENT_LABELS = {"core":"Core", "peri20":"Peri (0–20 µm)", "field20_100":"Independent field (20–100 µm)"}
SIZE_BINS = ["<50 um", "50-<100 um", ">=100 um"]
METRICS = [("beta_cells","core","Beta cells in core"), ("all_immune","core","Immune cells in core"), ("all_immune","peri20","Peri immune cells"), ("all_immune","field20_100","Surrounding immune cells")]
SOURCE_NOTE = "Selected public-app scientific input with current Gal3 macrophage mapping; rebuilt v22 is not used."
POPULATION_NOTE = "All panels use matched objects with complete core, 20 µm and 100 µm acquisition support and positive sampled areas; Beta-zero and immune-zero objects remain."
DENSITY_NOTE = "For each donor, average each focal object's count/observed area in cells/mm². Disease means average those donor values. Overlapping peri/field neighborhoods are focal-object measurements, not a unique tissue census."


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def subset(frame, **keys):
    result=frame
    for column,value in keys.items():
        if column not in result:raise ValueError(f"Missing source column {column}")
        result=result[result[column].eq(value)]
    return result.copy()


def all_size_summary_subset(frame, **keys):
    """Upstream group/test tables summarize the single all-size/all-Beta cohort.

    These tables intentionally omit constant cohort columns. Do not apply this
    bridge to size/subset comparisons or silently ignore arbitrary missing keys.
    """
    if keys.get("size_bin")!="All sizes" or keys.get("beta_subset")!="all":
        raise ValueError("Saved group/test tables cannot serve a stratified population")
    return subset(frame,**{k:v for k,v in keys.items() if k not in {"size_bin","beta_subset"}})


def endpoint_key(row):
    return "|".join(str(row.get(key,"")) for key in ["object_class","subtype_id","compartment","size_bin","beta_subset"])


def exact_test_legend(tests):
    if tests.empty:return "No inferential tests are attached to these descriptive panels."
    lines=[]
    for row in tests.to_dict("records"):
        if row.get("status")=="estimated":
            lines.append(f"{endpoint_key(row)}; {row['test']}; {row['comparison']}: statistic={row.get('statistic',np.nan):.8g}; df=({row.get('df_num',np.nan):.8g},{row.get('df_den',np.nan):.8g}); p={row.get('p_value',np.nan):.8g}; adjusted p={row.get('p_adjusted',np.nan):.8g}; planned slots={row.get('planned_slots',np.nan)}.")
        else:
            lines.append(f"{endpoint_key(row)}; {row.get('test')}; {row.get('comparison')}: not estimable; {row.get('reason','')}.")
    return "\n".join(lines)


def save(fig, stem, legend, out, manifest):
    paths=[]
    for suffix in ["png","svg"]:
        path=out/f"{stem}.{suffix}"
        fig.savefig(path,dpi=190,bbox_inches="tight",facecolor="white")
        paths.append(str(path.resolve()))
    plt.close(fig)
    legend_path=out/f"{stem}_legend.txt"
    legend_path.write_text(legend+"\n")
    manifest.append({"stem":stem,"png":paths[0],"svg":paths[1],"legend":str(legend_path.resolve())})


def panel(ax, donor, group, tests, title, ylabel, coordinates, panel_id, annotate_counts=True):
    donor=donor[np.isfinite(donor.mean_density)].copy()
    if donor.empty:
        ax.set_facecolor("#f3f5f6")
        ax.text(.5,.5,"No objects",transform=ax.transAxes,ha="center",va="center",color="#84919A")
        ax.set(xticks=range(3),xticklabels=GROUPS,title=title,ylabel=ylabel,ylim=(0,1))
        return
    if donor.duplicated("case_id").any():raise ValueError("Duplicate donor density within a figure panel")
    extent=[0.]
    for i,status in enumerate(GROUPS):
        values=donor[donor.donor_status.eq(status)].sort_values("case_id")
        ys=values.mean_density.to_numpy(float)
        xs=i+np.linspace(-.12,.12,len(ys)) if len(ys)>1 else np.full(len(ys),i,dtype=float)
        ax.scatter(xs,ys,s=25,color=COLORS[status],edgecolor="white",linewidth=.35,zorder=4)
        means=group[group.donor_status.eq(status)]
        if len(means)>1:raise ValueError("Duplicate disease mean in figure panel")
        if len(means):
            row=means.iloc[0]
            if int(row.n_donors)!=len(values):raise ValueError("Donor-summary denominator differs from plotted values")
            if len(ys) and not np.isclose(row.mean_of_donor_means,ys.mean(),atol=1e-10):raise ValueError("Saved disease mean differs from donor values")
            if pd.notna(row.lower) and pd.notna(row.upper):
                ax.errorbar(i+.21,row.mean_of_donor_means,yerr=[[row.mean_of_donor_means-row.lower],[row.upper-row.mean_of_donor_means]],fmt="_",ms=12,lw=1,color="#283846",capsize=3,zorder=5)
                extent.extend([row.lower,row.upper])
            else:
                ax.plot(i+.21,row.mean_of_donor_means,"_",ms=12,color="#283846")
        extent.extend(ys.tolist())
        if annotate_counts:
            ax.text(i,-.20,f"n={len(values)}\nN={int(values.n_objects.sum()):,}",transform=ax.get_xaxis_transform(),ha="center",va="top",fontsize=8,color="#425466")
        for x,row in zip(xs,values.to_dict("records")):
            coordinates.append({"panel":panel_id,"case_id":row["case_id"],"donor_status":status,"object_class":row.get("object_class"),"subtype_id":row.get("subtype_id"),"compartment":row.get("compartment"),"size_bin":row.get("size_bin"),"n_objects":row["n_objects"],"x":float(x),"y_density_cells_mm2":row["mean_density"]})
    low,high=float(np.nanmin(extent)),float(np.nanmax(extent))
    span=max(high-low,1.)
    cursor=high+.08*span
    pair=tests[tests.test.eq("Welch t-test") & tests.status.eq("estimated") & tests.p_adjusted.lt(.05)] if len(tests) else tests
    for row in pair.itertuples(index=False):
        a,b=GROUPS.index(row.group_1),GROUPS.index(row.group_2)
        ax.plot([a,a,b,b],[cursor,cursor+.025*span,cursor+.025*span,cursor],color="#263A47",lw=.9)
        stars="***" if row.p_adjusted<.001 else "**" if row.p_adjusted<.01 else "*"
        ax.text((a+b)/2,cursor+.025*span,stars,ha="center",va="bottom",fontsize=11)
        cursor+=.16*span
    ax.set(xticks=range(3),xticklabels=GROUPS,xlim=(-.4,2.55),ylim=(low-.06*span,cursor+.08*span),title=title,ylabel=ylabel)
    ax.axhline(0,color="#AAB4BB",lw=.55,zorder=0)


def equalize_y(axes):
    lows,highs=zip(*(ax.get_ylim() for ax in axes))
    lo,hi=min(lows),max(highs)
    for ax in axes:ax.set_ylim(lo,hi)


def main_density_figures(donor,group,tests,out,manifest,coords):
    fig,axes=plt.subplots(4,2,figsize=(12,14.2))
    used=[]
    for i,(identity,compartment,label) in enumerate(METRICS):
        for j,cl in enumerate(CLASSES):
            keys={"object_class":cl,"subtype_id":identity,"compartment":compartment,"size_bin":"All sizes","beta_subset":"all"}
            d=subset(donor,**keys);g=all_size_summary_subset(group,**keys);t=all_size_summary_subset(tests,**keys)
            used.append(t)
            panel(axes[i,j],d,g,t,CLASS_LABELS[cl] if i==0 else "",label+"\n(cells/mm²)" if j==0 else "",coords,f"direct:{cl}:{identity}:{compartment}")
        equalize_y(axes[i,:])
    fig.suptitle("Beta and immune cell densities in the matched object sample",fontsize=15,y=.995)
    fig.tight_layout(rect=[0,.10,1,.97],h_pad=3.8,w_pad=2)
    fig.text(.5,.026,"Dots: donor mean object density. Black marks: disease mean and 95% donor-mean interval. n = donors; N = objects.\nPeri: 0–20 µm band. Surrounding: independent 20–100 µm field. Asterisks use saved adjusted disease comparisons; exact statistics are in the legend.",ha="center",fontsize=9,color="#425466",linespacing=1.5)
    attached=pd.concat(used,ignore_index=True)
    legend="Direct Beta core and immune core/peri/independent-field densities. Each plotted point is one donor's arithmetic mean of the individual matched focal-object densities, not a pooled count/area and not a regression coefficient. Black disease means and their saved95% intervals come directly from the source summary CSV. n=donors and N=sum of sampled objects for that disease and panel. Rows share the same axis limits across the two physical classes. "+POPULATION_NOTE+" "+DENSITY_NOTE+" "+SOURCE_NOTE+" Asterisks mark saved adjusted Welch pairwise p<.05/.01/.001. Test multiplicity was applied upstream; this script creates no test, fit, ratio or slope.\n\n"+exact_test_legend(attached)
    save(fig,"direct_compartment_densities",legend,out,manifest)


def paired_figures(donor,out,manifest):
    broad=subset(donor,subtype_id="all_immune",size_bin="All sizes",beta_subset="all")
    fig,axes=plt.subplots(2,3,figsize=(13,8.8))
    plotrows=[]
    for i,cl in enumerate(CLASSES):
        for j,status in enumerate(GROUPS):
            d=subset(broad,object_class=cl,donor_status=status)
            if d.duplicated(["case_id","compartment"]).any():raise ValueError("Repeated donor-compartment point")
            sizes=d.groupby("case_id").n_objects.nunique()
            if sizes.gt(1).any():raise ValueError("Paired compartments use different focal object sets/counts")
            wide=d.pivot(index="case_id",columns="compartment",values="mean_density").reindex(columns=COMPARTMENTS)
            if wide.isna().any().any():raise ValueError("Paired donor trajectory has an unmatched compartment")
            for case,row in wide.iterrows():
                axes[i,j].plot(range(3),row.to_numpy(float),"o-",color=COLORS[status],alpha=.40,lw=.9,ms=3)
                for compartment,value in row.items():plotrows.append({"case_id":case,"object_class":cl,"donor_status":status,"compartment":compartment,"density_cells_mm2":value})
            axes[i,j].plot(range(3),wide.mean().to_numpy(float),"o-",color="#263A47",lw=2.2,ms=5,zorder=5)
            axes[i,j].set(xticks=range(3),xticklabels=["Core","Peri","20–100 µm field"],title=f"{status} · n={len(wide)}, N={int(d[d.compartment.eq('core')].n_objects.sum()):,}",ylabel=CLASS_LABELS[cl]+"\nImmune density (cells/mm²)" if j==0 else "")
            upper=max(1.,axes[i,j].get_ylim()[1])
            axes[i,j].set_ylim(bottom=-.03*upper)
            axes[i,j].axhline(0,color="#AAB4BB",lw=.55,zorder=0)
        equalize_y(axes[i,:])
    fig.suptitle("Core, peri and independent-field immune densities within each donor",fontsize=15,y=.99)
    fig.tight_layout(rect=[0,.12,1,.95],h_pad=3,w_pad=2)
    fig.text(.5,.025,"Thin lines connect the same donor's measurements from the same matched object set. Dark lines show arithmetic disease means.\nLinear axes are shared within each physical class. These are separate compartment densities; no localization fraction or slope is calculated.",ha="center",fontsize=9,color="#425466",linespacing=1.5)
    pd.DataFrame(plotrows).to_csv(out/"paired_compartment_plotdata.csv",index=False)
    legend="Paired broad-immune compartment trajectories. Thin lines connect each donor's mean object density in core,0–20µmperi and independent20–100µmfield from exactly the same matched focal-object set. Dark lines are arithmetic donor means within disease. Replication is at the donor level, with identical donor/class object counts across the three compartments; no within-donor observation is treated as an independent biological donor. n=donors; N=objects. "+POPULATION_NOTE+" "+DENSITY_NOTE+" "+SOURCE_NOTE+" There are no inferential comparisons between compartments in this descriptive figure and no ratio, slope or new statistical test."
    save(fig,"paired_compartment_donor_trajectories",legend,out,manifest)


def leaf_figures(donor,group,tests,out,manifest,coords):
    secondary=subset(donor,scope="secondary",size_bin="All sizes",beta_subset="all")
    labels=secondary[["subtype_id","subtype_label"]].drop_duplicates()
    priority={x:i for i,x in enumerate(["hematopoietic_cd45_unsubtyped","t_cell_unsubtyped","cd8a_t_cell","cd4_t_cell","b_cell","mac_lgals3pos","mac_lgals3neg"])}
    labels["order"]=labels.subtype_id.map(priority)
    if len(labels)!=7 or labels["order"].isna().any():raise ValueError("Unexpected exclusive immune-leaf vocabulary")
    labels=labels.sort_values("order")
    for cl in CLASSES:
        fig,axes=plt.subplots(7,3,figsize=(14,20))
        used=[]
        for i,identity in enumerate(labels.itertuples(index=False)):
            for j,compartment in enumerate(COMPARTMENTS):
                keys={"object_class":cl,"subtype_id":identity.subtype_id,"compartment":compartment,"size_bin":"All sizes","beta_subset":"all"}
                d=subset(donor,**keys);g=all_size_summary_subset(group,**keys);t=all_size_summary_subset(tests,**keys);used.append(t)
                panel(axes[i,j],d,g,t,COMPARTMENT_LABELS[compartment] if i==0 else "",identity.subtype_label+"\n(cells/mm²)" if j==0 else "",coords,f"leaves:{cl}:{identity.subtype_id}:{compartment}",annotate_counts=False)
            equalize_y(axes[i,:])
        support=subset(donor,object_class=cl,subtype_id="all_immune",compartment="core",size_bin="All sizes",beta_subset="all").groupby("donor_status").agg(n=("case_id","nunique"),N=("n_objects","sum")).reindex(GROUPS)
        counts="; ".join(f"{status}: n={int(row.n)}, N={int(row.N):,}" for status,row in support.iterrows())
        fig.suptitle(f"{CLASS_LABELS[cl]}: direct densities of seven exclusive immune identities",fontsize=15,y=.995)
        fig.text(.5,.972,counts+". Same matched sample in every panel; zero counts remain.",ha="center",fontsize=10,color="#425466")
        fig.tight_layout(rect=[0,.055,1,.955],h_pad=2.4,w_pad=2)
        fig.text(.5,.012,"Dots: donors; black marks: disease mean and 95% donor-mean interval. Linear scales are matched across compartments within each identity.\nThe seven identity leaves are mutually exclusive. Broad immune and pooled macrophage totals are not additional leaf categories. Exact tests are in the legend.",ha="center",fontsize=9,color="#425466",linespacing=1.5)
        attached=pd.concat(used,ignore_index=True)
        legend=f"{CLASS_LABELS[cl]}; seven exclusive immune leaves, each with separate core,peri and independent-field density. {counts}. All zero counts remain in each donor's matched sample and denominator. Each point is a donor arithmetic mean of individual object densities; groupmeans/95%intervals and adjusted comparisons are read unchanged from source CSVs. Horizontal scales are the same disease categories; vertical scales are shared across the three compartments within each identity, while different identity rows can have different limits. "+POPULATION_NOTE+" "+DENSITY_NOTE+" "+SOURCE_NOTE+" The leaves form a cell-identity partition; there is no additive broad/pooled-macrophage category. Asterisks use saved adjusted Welch tests; no new tests or fits are performed.\n\n"+exact_test_legend(attached)
        save(fig,f"immune_leaf_direct_densities_{cl.lower()}",legend,out,manifest)


def descriptive_groups(donor):
    """Reuse donor summary definitions for display means; no tests are created."""
    from scipy import stats
    rows=[]
    for status,part in donor.groupby("donor_status",observed=True):
        values=part.mean_density.dropna().to_numpy(float)
        if not len(values):continue
        mean=float(values.mean())
        half=stats.t.ppf(.975,len(values)-1)*stats.sem(values) if len(values)>1 else np.nan
        rows.append({"donor_status":status,"n_donors":len(values),"n_objects":int(part.loc[part.mean_density.notna(),"n_objects"].sum()),"mean_of_donor_means":mean,"lower":mean-half,"upper":mean+half})
    return pd.DataFrame(rows,columns=["donor_status","n_donors","n_objects","mean_of_donor_means","lower","upper"])


def size_figures(size_donor,out,manifest,coords):
    size_donor=subset(size_donor,subtype_id="all_immune",beta_subset="all")
    for cl in CLASSES:
        fig,axes=plt.subplots(3,3,figsize=(14,11))
        for i,compartment in enumerate(COMPARTMENTS):
            for j,size in enumerate(SIZE_BINS):
                d=subset(size_donor,object_class=cl,compartment=compartment,size_bin=size)
                g=descriptive_groups(d)
                panel(axes[i,j],d,g,pd.DataFrame(),size.replace("50-<100","50–<100").replace(">=100","≥100").replace("um","µm") if i==0 else "",COMPARTMENT_LABELS[compartment]+"\n(cells/mm²)" if j==0 else "",coords,f"size:{cl}:{compartment}:{size}")
            equalize_y(axes[i,:])
        fig.suptitle(f"{CLASS_LABELS[cl]}: direct immune densities by geometric core size",fontsize=15,y=.995)
        fig.tight_layout(rect=[0,.11,1,.96],h_pad=4,w_pad=2)
        fig.text(.5,.025,"Each donor point is a mean of object densities within that geometric size bin; black marks show disease mean and 95% donor-mean interval.\nn = donors with objects; N = objects. Empty populations remain unobserved. Size panels are descriptive and carry no hypothesis tests.",ha="center",fontsize=9,color="#425466",linespacing=1.5)
        legend=f"{CLASS_LABELS[cl]}; broad immune direct density in three compartments and three geometric core-size strata. Equivalent-circle diameter is sqrt(4×corearea/pi), using<50,50–<100and≥100µm. Donor points average object densities within each stratum, retaining immune-zero and Beta-zero objects. Black means/95%tintervals summarize available donor means, with n>1 required for an interval. A donor with no objects in a size stratum is unobserved, not a zero-density observation. n=donors with measured objects; N=objects. Same matched-support definition as the main panels applies before size stratification. Linear scales are shared across size bins within each compartment. "+POPULATION_NOTE+" "+DENSITY_NOTE+" "+SOURCE_NOTE+" There are no size significance tests or interaction claims."
        save(fig,f"direct_immune_densities_by_size_{cl.lower()}",legend,out,manifest)


def validate(donor,group,tests,size_donor):
    minimal={"case_id","donor_status","object_class","scope","subtype_id","subtype_label","compartment","n_objects","mean_density","size_bin","beta_subset","support"}
    for label,frame in [("donor",donor),("size donor",size_donor)]:
        if minimal-set(frame):raise ValueError(f"Missing {label} columns: {minimal-set(frame)}")
        if frame.case_id.astype(str).eq("78").any():raise ValueError("Excluded donor78 present")
        if not frame.donor_status.isin(GROUPS).all() or not frame.object_class.isin(CLASSES).all():raise ValueError("Unknown cohort or physical class")
        if frame.duplicated(["case_id","object_class","subtype_id","compartment","size_bin","beta_subset","support"]).any():raise ValueError(f"Duplicate{label} endpoint/case")
        if not frame.support.eq("matched_all_three").all():raise ValueError("Mixed support populations in main presentation")
        if frame.loc[frame.n_objects.eq(0),"mean_density"].notna().any():raise ValueError("Empty population is encoded as measured density")
        if frame.loc[frame.mean_density.notna(),"mean_density"].lt(0).any():raise ValueError("Negative direct density")
    main=subset(donor,scope="primary",size_bin="All sizes",beta_subset="all")
    if not donor.size_bin.eq("All sizes").all() or not donor.beta_subset.eq("all").all():raise ValueError("Main saved group/test tables require the single all-size/all-Beta cohort")
    if main.groupby(["case_id","object_class"]).n_objects.nunique().gt(1).any():raise ValueError("Primary metrics have unmatched object counts")
    if not set(zip(main.subtype_id,main.compartment))==set((a,b) for a,b,_ in METRICS):raise ValueError("Unexpected primary endpoints")
    if not {"mean_of_donor_means","lower","upper","n_donors"}.issubset(group):raise ValueError("Saved disease summaries are incomplete")
    if not {"test","comparison","status","p_value","p_adjusted"}.issubset(tests):raise ValueError("Saved disease comparisons are incomplete")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--statistics-root",type=Path,required=True,help="Analysis bundle containing analysis_protocol.json and the statistics/ CSV subdirectory")
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--rerender",action="store_true")
    args=parser.parse_args()
    src=args.statistics_root.resolve();out=args.output.resolve()
    if out==src or src in out.parents:raise ValueError("Figure outputs must be outside the statistics input root")
    names=["donor_densities.csv","group_density_summaries.csv","disease_tests.csv","size_donor_densities.csv"]
    tables=src/"statistics" if (src/"statistics/donor_densities.csv").is_file() else src
    paths={name:tables/name for name in names}
    paths["analysis_protocol.json"]=src/"analysis_protocol.json"
    hashes={str(path):digest(path) for path in paths.values()}
    audit_path=out/"direct_compartment_figure_audit.json"
    if audit_path.exists():
        previous=json.loads(audit_path.read_text())
        if not args.rerender or previous.get("input_sha256")!=hashes:raise ValueError("Rerender requires unchanged source hashes and an explicit flag")
    protocol=json.loads(paths["analysis_protocol.json"].read_text())
    donor=pd.read_csv(paths["donor_densities.csv"],dtype={"case_id":str})
    group=pd.read_csv(paths["group_density_summaries.csv"])
    tests=pd.read_csv(paths["disease_tests.csv"])
    sizes=pd.read_csv(paths["size_donor_densities.csv"],dtype={"case_id":str})
    validate(donor,group,tests,sizes)
    out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    manifests=[];coordinates=[]
    main_density_figures(donor,group,tests,out,manifests,coordinates)
    paired_figures(donor,out,manifests)
    leaf_figures(donor,group,tests,out,manifests,coordinates)
    size_figures(sizes,out,manifests,coordinates)
    coord=pd.DataFrame(coordinates);coord.to_csv(out/"direct_density_plot_coordinates.csv",index=False)
    audit={"date":"2026-11-18","source_note":SOURCE_NOTE,"source_protocol":protocol,"figures":manifests,"direct_density_no_localization_ratio":True,"no_beta_density_regression_or_slope":True,"new_inferential_tests":0,"Prism_exports":0,"donor_points":len(coord),"input_sha256":hashes,"script_sha256":digest(Path(__file__).resolve()),"output_sha256":{str(Path(row[key])):digest(Path(row[key])) for row in manifests for key in ["png","svg","legend"]}}
    audit_path.write_text(json.dumps(audit,indent=2)+"\n")
    pd.DataFrame(manifests).to_csv(out/"direct_compartment_figure_manifest.csv",index=False)
    print(json.dumps({"figures":len(manifests),"donor_points":len(coord),"new_tests":0,"source":SOURCE_NOTE},indent=2))


if __name__=="__main__":main()
