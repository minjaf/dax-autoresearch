"""Post-prediction mouse summaries. UMI-stratified results have descriptive interpretation."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

def summarize(data,design,put,calls,top,margin,detected,names,expression,query_genes):
    obs=pd.read_csv(data/"observations.tsv",sep="\t");assert len(obs)==len(calls)
    des=pd.read_csv(design,sep="\t").set_index("mouse")
    obs["animal"]=obs.mouse.map(des.public_mouse);obs["group"]=obs.mouse.map(des.group)
    assert obs.animal.notna().all() and des.groupby("group").size().to_dict()=={"control":2,"deletion":2}
    obs["call"]=calls;obs["assigned"]=calls!="uncertain";obs["score"]=top;obs["margin"]=margin;obs["markers"]=detected
    obs["doublet"]=obs.predicted_doublet.astype(str).str.lower().map({"true":True,"false":False})
    assert obs.doublet.notna().all()
    composition=pd.crosstab([obs.animal,obs.group],obs.call).reindex(columns=[*names,"uncertain"],fill_value=0)
    long=composition.stack().rename("cells").reset_index()
    long["fraction"]=long.cells/long.groupby("animal").cells.transform("sum");put(long,"mouse_lineages")
    effect=[]
    for lab,rows in long.groupby("call"):
        c=rows[rows.group=="control"].fraction.to_numpy();d=rows[rows.group=="deletion"].fraction.to_numpy()
        deltas=(d[:,None]-c[None,:]).ravel()
        loo=[np.delete(d,k).mean()-c.mean() for k in range(2)]+[d.mean()-np.delete(c,k).mean() for k in range(2)]
        effect.append([lab,d.mean()-c.mean(),deltas.min(),deltas.max(),min(loo),max(loo)])
    put(pd.DataFrame(effect,columns=["lineage","delta_deletion_minus_control","smallest_pairwise_delta","largest_pairwise_delta","min_leave_one_mouse_out","max_leave_one_mouse_out"]),"lineage_reproducibility")
    qc=[]
    for (animal,group),g in obs.groupby(["animal","group"]):
        qc.append([animal,group,len(g),g.assigned.mean(),g.total_counts.median(),g.n_genes_by_counts.median(),g.pct_counts_mt.median(),(g.pct_counts_mt>=10).mean(),g.doublet.sum(),g.doublet_score.median(),g.markers.median(),g.score.median(),g.margin.median(),spearmanr(g.total_counts,g.margin).statistic])
    put(pd.DataFrame(qc,columns=["animal","group","cells","assigned_fraction","median_reported_umi","median_genes","median_mt_pct","mt_ge10_fraction","predicted_doublets","median_doublet_score","median_detected_classifier_genes","median_top_correlation","median_margin","spearman_depth_vs_margin"]),"mouse_qc")
    methods=[]
    for method in ("celltype_manual","celltype_custom_majority_voting","celltype_custom_independant","celltype_default"):
        table=obs.groupby(["animal","group",method,"call"]).size().reset_index(name="cells")
        table.rename(columns={method:"original_label"},inplace=True);table["original_method"]=method;methods.append(table)
    put(pd.concat(methods,ignore_index=True),"annotation_comparison")
    obs["depth_bin"]=pd.cut(obs.total_counts,[0,1000,2000,4000,8000,np.inf],right=False).astype(str)
    bins=obs.groupby(["animal","depth_bin"]).size().unstack(fill_value=0)
    good=bins.columns[(bins>=30).all(0)]
    w=(bins[good].div(bins[good].sum(1),axis=0)).mean(0)
    rates=obs.groupby(["animal","group","depth_bin"]).agg(cells=("call","size"),assigned_fraction=("assigned","mean"),median_margin=("margin","median")).reset_index()
    put(rates,"depth_strata")
    summary=[];profile=[]
    for (a,g),sub in obs.groupby(["animal","group"]):
        rates2=sub.groupby("depth_bin").assigned.mean()
        summary.append([a,g,sub.assigned.mean(),sum(w[b]*rates2[b] for b in good),sum(sub.depth_bin.isin(good)),len(sub)])
        freqs=pd.crosstab(sub.depth_bin,sub.call,normalize="index").reindex(index=good,columns=[*names,"uncertain"],fill_value=0)
        for name in freqs:
            profile.append([a,g,name,float((freqs[name]*w).sum())])
    put(pd.DataFrame(summary,columns=["animal","group","raw_assigned_fraction","depth_standardized_assigned_fraction","cells_in_common_bins","total_cells"]),"depth_standardized")
    put(pd.DataFrame(profile,columns=["animal","group","lineage","depth_standardized_fraction"]),"depth_standardized_lineages")
    outcomes=["Nr0b1","Sox9","Gk","Wnt4","Amh","Cyp11a1","Star","Insl3","Cyp17a1"]
    outcomes=[gene for gene in outcomes if gene in query_genes]
    normalized=np.expm1(expression[:,[query_genes.index(gene) for gene in outcomes]].toarray())
    measurements=[]
    for (a,g,label),idx in obs.groupby(["animal","group","call"]).indices.items():
        for j,gene in enumerate(outcomes):
            vals=normalized[idx,j]
            measurements.append([a,g,label,gene,len(idx),(vals>0).mean(),vals.mean()])
    put(pd.DataFrame(measurements,columns=["animal","group","lineage","gene","cells","fraction_detected","mean_cp10k"]),"held_out_expression")
    return w.to_dict()
