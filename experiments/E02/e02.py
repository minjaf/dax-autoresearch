#!/usr/bin/env python3
"""Blind rete/Sertoli marker module regrouping; mouse-level E15.5 experiment."""
import argparse
import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from pathlib import Path
from scipy import sparse

MARKERS = {
    "rete": ["Pax8", "Ncam1", "Tbx2"],
    "sertoli": ["Amh", "Dhh", "Ptgds", "Cst9"],
    "tubule": ["Pax2", "Lhx1", "Hnf1b", "Kcnj1"],
    "ovarian": ["Foxl2", "Fst", "Irx3", "Wnt4"],
    "germ": ["Ddx4", "Dazl", "Dppa3"],
    "steroidogenic": ["Star", "Cyp11a1", "Hsd3b1", "Cyp17a1"],
    "parent_a": ["Gata4", "Nr5a1", "Wt1", "Lhx9"],
    "heldout": ["Nr0b1", "Gk", "Sox9"],
}
MARKER_UNION = sorted(set(g for v in MARKERS.values() for g in v))
MIXED_GENES = set(MARKERS["rete"] + MARKERS["sertoli"])
PROGRAMS = ["rete", "sertoli", "tubule", "ovarian", "germ", "steroidogenic"]
DEFAULT_SEED = 20261209


def read_gene_file(path):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    if not rows:
        raise ValueError("Gene file is empty")
    genes = [r[0].strip() for r in rows if r and r[0].strip()]
    if genes and genes[0].lower() in ("_index", "gene", "genes", "symbol"):
        genes = genes[1:]
    if len(set(genes)) != len(genes):
        raise ValueError("Gene symbols must be unique")
    return genes


def read_obs(path):
    obs = pd.read_csv(path, sep="\t", dtype={"_index": str, "mouse": str})
    required = ["_index", "mouse", "total_counts", "pct_counts_mt",
                "doublet_score", "predicted_doublet", "celltype_manual",
                "celltype_custom_independant", "celltype_custom_majority_voting"]
    missing = [x for x in required if x not in obs.columns]
    if missing:
        raise ValueError("Missing observations columns: " + ", ".join(missing))
    obs["_index"] = obs["_index"].astype(str)
    obs["mouse"] = obs["mouse"].astype(str)
    if obs["_index"].duplicated().any():
        raise ValueError("Observation cell IDs are not unique")
    return obs


def make_scores(x, names):
    name_index = {g: i for i, g in enumerate(names)}
    n = x.shape[0]
    values = {}
    detected = {}
    for gene in MARKER_UNION:
        if gene in name_index:
            v = np.maximum(x[:, name_index[gene]], 0.0)
        else:
            v = np.zeros(n, dtype=np.float32)
        values[gene] = v
        detected[gene] = v > 0
    score = {}
    count = {}
    for program, genes in MARKERS.items():
        vv = np.column_stack([values[g] for g in genes if g in name_index])
        dd = np.column_stack([detected[g] for g in genes])
        score[program] = vv.mean(axis=1)
        count[program] = dd.sum(axis=1)
    parent = count["parent_a"] >= 2
    baseline = parent & (count["rete"] >= 2) & (count["sertoli"] >= 2) \
        & (score["rete"] >= math.log(2)) & (score["sertoli"] >= math.log(2))
    strict = parent & (count["rete"] >= 2) & (count["sertoli"] >= 3) \
        & (score["rete"] >= math.log(3)) & (score["sertoli"] >= math.log(3))
    loose = parent & (count["rete"] >= 1) & (count["sertoli"] >= 1) \
        & (score["rete"] >= math.log(1.5)) & (score["sertoli"] >= math.log(1.5))
    near = parent & ~baseline & (count["rete"] >= 1) & (count["sertoli"] >= 1) \
        & (count["rete"] >= 1) & (count["sertoli"] >= 1) \
        & (score["rete"] >= math.log(1.5)) & (score["sertoli"] >= math.log(1.5))
    program_on = {p: (count[p] >= 2) for p in PROGRAMS}
    n_on=np.sum(np.stack(list(program_on.values())),axis=0)
    competing=np.logical_or.reduce([program_on[p] for p in ("tubule","germ","ovarian","steroidogenic")])
    labels=np.full(n,"unclassified",dtype=object)
    labels[parent]="parent_other"
    for p in PROGRAMS:labels[(n_on==1)&program_on[p]]=p+"_only"
    labels[n_on>1]="ambiguous_multiple_programs"
    labels[loose & ~competing]="weak_or_near_mixed"
    labels[baseline & ~competing]="mixed_marker_candidate"
    labels[baseline & competing]="mixed_with_competing_program"
    return {
        "values": values, "detected": detected, "score": score, "count": count,
        "parent": parent, "baseline": baseline, "strict": strict, "loose": loose,
        "near": near, "program_on": program_on, "incompatible": competing,
        "labels": labels,
    }


def mad_mask(obs):
    keep = np.ones(len(obs), dtype=bool)
    groups = obs.groupby("mouse", sort=False).indices
    ds = pd.to_numeric(obs["doublet_score"], errors="coerce").to_numpy(float)
    mt = pd.to_numeric(obs["pct_counts_mt"], errors="coerce").to_numpy(float)
    depth = pd.to_numeric(obs["total_counts"], errors="coerce").to_numpy(float)
    for ids in groups.values():
        ids = np.asarray(ids, dtype=int)
        valid = ids[np.isfinite(ds[ids])]
        if len(valid):
            cutoff = np.quantile(ds[valid], 0.95)
            keep[ids[ds[ids] > cutoff]] = False
        valid = ids[np.isfinite(mt[ids])]
        if len(valid):
            cutoff = np.quantile(mt[valid], 0.95)
            keep[ids[(mt[ids] > cutoff) | (mt[ids] > 20)]] = False
        valid = ids[np.isfinite(depth[ids]) & (depth[ids] >= 0)]
        if len(valid):
            z = np.log1p(depth[valid])
            med = np.median(z)
            mad = np.median(np.abs(z - med))
            if mad > 0:
                keep[valid[np.abs(z - med) > 3 * 1.4826 * mad]] = False
    return keep


def genotypes(obs):
    mapping = {"1A5": "del", "2C3": "del", "1B4": "WT", "2B6": "WT"}
    return obs["mouse"].map(mapping).fillna("unmapped").to_numpy()


def rate_table(obs, calls, parent, eligible=None):
    if eligible is None:
        eligible = np.ones(len(obs), dtype=bool)
    geno = genotypes(obs)
    rows = []
    for mouse in sorted(obs["mouse"].unique()):
        ix = obs["mouse"].to_numpy() == mouse
        den_all = int(ix.sum())
        den = int((ix & eligible).sum())
        num = int((ix & eligible & calls).sum())
        par = int((ix & eligible & parent).sum())
        parnum = int((ix & eligible & parent & calls).sum())
        rows.append({
            "mouse": mouse, "genotype_reporting_only": str(geno[np.flatnonzero(ix)[0]]),
            "all_cells": den_all, "eligible_cells": den,
            "candidate_numerator": num,
            "candidate_fraction_all_cells": num / den_all if den_all else None,
            "candidate_fraction_eligible": num / den if den else None,
            "parent_cells": par, "candidate_parent_numerator": parnum,
            "candidate_fraction_parent": parnum / par if par else None,
        })
    return rows


def difference_mean(rows, key, eligible_mice=("1A5", "2C3", "1B4", "2B6")):
    vals = {r["mouse"]: r[key] for r in rows}
    if not all(m in vals and vals[m] is not None for m in eligible_mice):
        return None
    d = np.mean([vals[m] for m in ("1A5", "2C3")])
    w = np.mean([vals[m] for m in ("1B4", "2B6")])
    loo = {}
    for omitted in eligible_mice:
        ds = [vals[m] for m in ("1A5", "2C3") if m != omitted]
        ws = [vals[m] for m in ("1B4", "2B6") if m != omitted]
        if ds and ws:
            loo[omitted] = float(np.mean(ds) - np.mean(ws))
    return {"del_mean": float(d), "WT_mean": float(w), "difference_del_minus_WT": float(d-w),
            "leave_one_animal_out": loo}



def control_panels(mat, genes, reps, seed):
    """Global marker prevalence and mean positive log expression, genotype blind."""
    idx={g:i for i,g in enumerate(genes)}
    det=np.zeros(len(genes),np.int64); sums=np.zeros(len(genes))
    for start in range(0,mat.nnz,2_000_000):
        ii=mat.indices[start:start+2_000_000]; v=mat.data[start:start+2_000_000]
        if not (np.isfinite(v).all() and (v>=0).all()): raise ValueError("Invalid expression")
        det+=np.bincount(ii[v>0],minlength=len(genes));sums+=np.bincount(ii,weights=v,minlength=len(genes))
    prev=det/mat.shape[0]; pos=sums/np.maximum(det,1)
    p=np.clip(prev,.5/mat.shape[0],1-.5/mat.shape[0])
    feats=np.column_stack([np.log(p/(1-p)),np.log(np.maximum(pos,1e-8))])
    candidates=np.array([i for i,g in enumerate(genes) if g not in MARKER_UNION and det[i]>0])
    scale=np.maximum(np.percentile(feats[candidates],75,axis=0)-np.percentile(feats[candidates],25,axis=0),.1)
    neighbors={}; diag=[]
    for g in MARKERS["rete"]+MARKERS["sertoli"]:
        j=idx[g]; dist=(((feats[candidates]-feats[j])/scale)**2).sum(axis=1)
        available=candidates[np.argsort(dist,kind="stable")[:25]]
        neighbors[g]=available
        for k in available:diag.append((g,genes[k],prev[j],prev[k],pos[j],pos[k]))
    panels=[];rng=np.random.default_rng(seed)
    for _ in range(reps):
        selected=[]
        for g,nearby in neighbors.items():
            pool=[int(k) for k in nearby if k not in selected]
            selected.append(int(rng.choice(pool)))
        panels.append([genes[k] for k in selected])
    return panels,diag


def load(args,obs):
    if args.h5ad:
        import h5py
        with h5py.File(args.h5ad,"r") as h:
            x=h["raw/X"]
            if x.attrs["encoding-type"] not in ("csr_matrix",b"csr_matrix"):raise ValueError("Expected CSR raw/X")
            if h["obs/_index"].asstr()[:].tolist()!=obs["_index"].tolist():raise ValueError("Mismatched row IDs")
            genes=h["raw/var/_index"].asstr()[:].tolist()
            mat=sparse.csr_matrix((x["data"][:],x["indices"][:],x["indptr"][:]),shape=tuple(x.attrs["shape"]))
    else:
        root=Path(args.csr_dir)
        if not (root/"complete").exists():raise ValueError("Incomplete CSR export")
        ar=[np.load(root/(k+".npy"),mmap_mode="r") for k in ("data","indices","indptr")]
        genes=read_gene_file(args.genes)
        mat=sparse.csr_matrix(tuple(ar),shape=tuple(json.loads((root/"shape.json").read_text())),copy=False)
    if mat.shape!=(len(obs),len(genes)) or len(genes)!=len(set(genes)):raise ValueError("Mismatched shape/genes")
    return mat,genes


def write(out,name,rows):
    pd.DataFrame(rows).to_csv(out/name,sep="\t",index=False,float_format="%.9g",na_rep="NA")


def depth_standardize(obs, main, parent):
    """Compare common depth strata; weights are the mean of four animal histograms."""
    counts=obs.total_counts.to_numpy(); mice=sorted(obs.mouse.unique())
    bins=np.digitize(counts, [1000,2000,4000,8000,16000])
    names=["<1000","1000-1999","2000-3999","4000-7999","8000-15999",">=16000"]
    res=[];std=[]
    for denom,eligible in [("parent",parent),("all",np.ones(len(obs),bool))]:
        ds=np.array([[((obs.mouse.to_numpy()==m)&(bins==b)&eligible).sum() for b in range(6)] for m in mice])
        ns=np.array([[((obs.mouse.to_numpy()==m)&(bins==b)&eligible&main).sum() for b in range(6)] for m in mice])
        common=(ds>=20).all(axis=0)
        if not common.any():continue
        weights=(ds[:,common]/ds[:,common].sum(axis=1,keepdims=True)).mean(axis=0)
        for i,m in enumerate(mice):
            frac=float(weights@(ns[i,common]/ds[i,common]))
            std.append(dict(mouse=m,denominator=denom,eligible=int(ds[i].sum()),common_support=int(ds[i,common].sum()),standardized_fraction=frac))
            for b,label in enumerate(names):
                res.append(dict(mouse=m,denominator=denom,depth_bin=label,numerator=ns[i,b],n=ds[i,b],
                                shared_weight=weights[np.flatnonzero(common).tolist().index(b)] if common[b] else 0))
    return res,std


def process(mat,genes,obs,out,reps,seed):
    panels,diag=control_panels(mat,genes,reps,seed)
    names=sorted(set(genes).intersection(MARKER_UNION) | {g for p in panels for g in p})
    j={g:i for i,g in enumerate(genes)};x=mat[:,[j[g] for g in names]].toarray()
    idx={g:i for i,g in enumerate(names)}
    sc=make_scores(x,names);parent=sc["parent"];comp=sc["incompatible"];main=sc["baseline"]&~comp
    mouse=obs.mouse.to_numpy(); mice=sorted(set(mouse));allcells=np.ones(len(obs),bool)
    ds=obs["doublet_score"]; tail=(ds<=ds.groupby(obs.mouse).transform(lambda s:s.quantile(.95))).to_numpy()
    qc={"all":allcells,"doublet_tail_excluded":tail,"qc_combined":mad_mask(obs)}
    groups=[(k,q,sc[k]&~comp,eligible) for k in ("baseline","loose","strict") for q,eligible in qc.items()]
    groups += [("Pax8_positive_baseline","all",main&sc["detected"]["Pax8"],allcells),
               ("before_competing_exclusion","all",sc["baseline"],allcells),
               ("mixed_with_competing_program","all",sc["baseline"]&comp,allcells)]
    groups.extend((p+"_program","all",sc["program_on"][p],allcells) for p in ("germ","steroidogenic","tubule","ovarian"))
    rates=[]; effects=[]
    for rule,q,flag,eligible in groups:
        rows=rate_table(obs,flag,parent,eligible)
        rates.extend(dict(rule=rule,qc=q,**r) for r in rows)
        for den in ("candidate_fraction_eligible","candidate_fraction_parent"):
            e=difference_mean(rows,den)
            if e:effects.append(dict(rule=rule,qc=q,denominator=den,del_mean=e["del_mean"],wt_mean=e["WT_mean"],del_minus_wt=e["difference_del_minus_WT"],
                                    **{"omit_"+m:v for m,v in e["leave_one_animal_out"].items()}))
    depth,std=depth_standardize(obs,main,parent)
    for den in ("all","parent"):
        res=[v for v in std if v["denominator"]==den]
        e=difference_mean(res,"standardized_fraction")
        if e:effects.append(dict(rule="common_depth_standardized",qc="all",denominator=den,del_mean=e["del_mean"],wt_mean=e["WT_mean"],
                                  del_minus_wt=e["difference_del_minus_WT"],**{"omit_"+m:v for m,v in e["leave_one_animal_out"].items()}))
    write(out,"per_mouse.tsv",rates);write(out,"contrasts.tsv",effects)
    write(out,"depth_strata.tsv",depth);write(out,"depth_standardized.tsv",std)
    matchcols="marker background_gene marker_prevalence background_prevalence marker_positive_mean background_positive_mean".split()
    write(out,"matched_genes.tsv",[dict(zip(matchcols,t)) for t in diag])
    null={m:[] for m in mice}
    for panel in panels:
        a=x[:,[idx[g] for g in panel[:3]]];b=x[:,[idx[g] for g in panel[3:]]]
        flag=parent&~comp&((a>0).sum(axis=1)>=2)&((b>0).sum(axis=1)>=2)&(a.mean(axis=1)>=np.log(2))&(b.mean(axis=1)>=np.log(2))
        for m in mice:
            ix=mouse==m
            null[m].append((flag&ix).sum()/(parent&ix).sum())
    controls=[];held=[];cross=[]
    for m in mice:
        ix=mouse==m
        controls.append(dict(mouse=m,parent_n=int((parent&ix).sum()),observed_n=int((ix&main).sum()),
               observed_fraction=(ix&main).sum()/(ix&parent).sum(),panels=reps,null_mean=np.mean(null[m]),
               null_q025=np.quantile(null[m],.025),null_q975=np.quantile(null[m],.975)))
        states={"all":allcells,"parent":parent,"parent_other_including_nonmixed":parent&~main}
        states.update({s:sc["labels"]==s for s in sorted(set(sc["labels"]))})
        for s,flag in states.items():
            for g in MARKERS["heldout"]:
                v=sc["values"][g][ix&flag]
                held.append(dict(mouse=m,state=s,n_cells=len(v),gene=g,mean_log1p_cp10k=v.mean() if len(v) else None,
                                 fraction_detected=(v>0).mean() if len(v) else None))
        for col in ("celltype_manual","celltype_custom_independant","celltype_custom_majority_voting"):
            counts=Counter(zip(sc["labels"][ix],obs.loc[ix,col].fillna("unknown")))
            cross.extend(dict(mouse=m,marker_state=s,annotation=col,previous_label=l,n_cells=n) for (s,l),n in sorted(counts.items()))
    write(out,"control_summary.tsv",controls);write(out,"heldout.tsv",held);write(out,"cross_tabs.tsv",cross)
    info=dict(cells=len(obs),genes=len(genes),missing_markers=sorted(set(MARKER_UNION)-set(genes)),random_seed=seed,null_panels=reps,
              flagged_doublets=int(obs.predicted_doublet.astype(str).str.lower().eq("true").sum()),marker_panels=MARKERS)
    (out/"diagnostics.json").write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info))

def self_test():
    rng=np.random.default_rng(18); genes=MARKER_UNION+["null%d"%j for j in range(40)]
    x=np.zeros((8,len(genes)),np.float32); j={g:i for i,g in enumerate(genes)}
    for r,gs in enumerate([["Gata4","Wt1","Pax8","Tbx2","Amh","Dhh","Ptgds"],
         ["Gata4","Wt1","Ncam1","Amh"],["Gata4","Wt1","Pax8","Tbx2","Amh","Dhh","Star","Cyp11a1"],
         ["Pax2","Lhx1"],["Foxl2","Fst"],["Ddx4","Dazl"],["Star","Cyp11a1"],[]]):
        x[r,[j[g] for g in gs]]=4
    x[:,len(MARKER_UNION):]=rng.integers(0,4,(8,40))
    s=make_scores(x,genes)
    assert s["strict"][0] and s["labels"][0]=="mixed_marker_candidate"
    assert s["loose"][1] and not s["baseline"][1]
    assert s["baseline"][2] and s["incompatible"][2]
    assert s["labels"][3:].tolist()==["tubule_only","ovarian_only","germ_only","steroidogenic_only","unclassified"]
    x[:,[j[g] for g in MARKERS["heldout"]]]=14
    assert np.array_equal(s["labels"],make_scores(x,genes)["labels"])
    mat=sparse.csr_matrix(x)
    p,_=control_panels(mat,genes,5,11)
    assert p==control_panels(mat,genes,5,11)[0]
    assert all(len(set(v))==7 and not set(v).intersection(MARKER_UNION) for v in p)
    print("PASS: frozen rules, exclusion and missing-state logic, held-out genes, matched controls")

def main():
    ap=argparse.ArgumentParser(description=__doc__);inp=ap.add_mutually_exclusive_group()
    inp.add_argument("--h5ad");inp.add_argument("--csr-dir");ap.add_argument("--genes");ap.add_argument("--obs")
    ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");ap.add_argument("--markers-only",action="store_true")
    ap.add_argument("--seed",type=int,default=DEFAULT_SEED);ap.add_argument("--null-reps",type=int,default=200)
    a=ap.parse_args()
    if a.self_test:self_test();return
    if a.markers_only:print("\n".join(MARKER_UNION));return
    if not a.obs or not a.out or not(a.h5ad or (a.csr_dir and a.genes)) or a.null_reps<1:ap.error("Provide metadata, data, output and positive null replicates")
    a.out.mkdir(exist_ok=True,parents=True);obs=read_obs(a.obs);mat,genes=load(a,obs)
    process(mat,genes,obs,a.out,a.null_reps,a.seed)

if __name__=="__main__":
    main()
