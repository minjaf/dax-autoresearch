"""Reference-only training and cell-level held-capture/stage validation. See README for input conventions."""
import sys,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from classifier import OUTCOME_GENES, templates, cosine_scores
from summarize import summarize

ref,data,design,out=map(Path,sys.argv[1:5])
exclude_globin=sys.argv[5:]==["--exclude-globin"]
if sys.argv[5:] and not exclude_globin:raise ValueError("Unexpected mode")
out.mkdir(parents=True,exist_ok=True)
def put(frame,name):frame.to_csv(out/(name+".tsv"),sep="\t",index=False,float_format="%.6g")
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(8388608),b""):h.update(b)
    return h.hexdigest()
R=pd.read_csv(ref/"selected_reference.tsv",sep="\t")
rg=(ref/"reference_genes.tsv").read_text().splitlines()
qg=pd.read_csv(data/"raw-var-names.tsv",sep="\t",keep_default_na=False).iloc[:,0].tolist()
assert len(qg)==len(set(qg))
freq=pd.Series(rg).value_counts();lookup={g:i for i,g in enumerate(qg)}
ri=np.array([i for i,g in enumerate(rg) if freq[g]==1 and g in lookup],int)
genes=np.array(rg)[ri];qi=np.array([lookup[g] for g in genes],int)
elig=np.array([g.casefold() not in OUTCOME_GENES and not g.lower().startswith(("mt-","rps","rpl","gm"))
               and not g.endswith("Rik") and g not in ("Xist","Tsix","Ddx3y","Eif2s3y","Kdm5d","Uty") for g in genes])
if exclude_globin:elig &= np.array([not g.lower().startswith(("hba-","hbb-")) for g in genes])
assert len(genes)>1000
triples=np.memmap(ref/"selected.bin",dtype="<u4",mode="r").reshape(-1,3)
x=sparse.coo_matrix((triples[:,2].astype("f4"),(triples[:,1],triples[:,0])),shape=(len(R),len(rg))).tocsr()
lib=np.asarray(x.sum(1)).ravel();assert np.all(lib>0)
x=sparse.diags(10000/lib).dot(x).tocsr();np.log1p(x.data,out=x.data);x=x[:,ri].tocsr()
profiles=[];labels=[];captures=[]
for (capture,lineage),indices in R.groupby(["capture","label"]).indices.items():
    profiles.append(np.asarray(x[indices].mean(0)).ravel());captures.append(capture);labels.append(lineage)
profiles=np.asarray(profiles);labels=np.asarray(labels);captures=np.asarray(captures)
def fit(mask):
    p,l=profiles[mask],labels[mask]; lineage=sorted(set(l))
    mu=np.stack([p[l==label].mean(0) for label in lineage])
    var=np.stack([p[l==label].var(0) for label in lineage]).mean(0)
    rows=[]
    for i,label in enumerate(lineage):
        delta=mu[i]-np.delete(mu,i,axis=0).max(0)
        score=delta/(.12+np.sqrt(var));cand=np.flatnonzero(elig & (delta>0) & (mu[i]>.15))
        best=cand[np.argsort(-score[cand],kind="stable")[:30]]
        rows.extend((label,int(j),float(score[j])) for j in best)
    feat=np.unique([row[1] for row in rows]);assert len(feat)>=20
    assert not set(g.casefold() for g in genes[feat]) & OUTCOME_GENES
    names,c=templates(p,l,feat)
    return np.asarray(names),c,feat,rows
def predict(matrix,cols,names,centroids):
    sc=cosine_scores(matrix,centroids,cols,512)
    order=np.argsort(sc,axis=1);i=np.arange(matrix.shape[0]);ix=order[:,-1]
    top=sc[i,ix];margin=top-sc[i,order[:,-2]]
    detected=np.asarray((matrix[:,cols]>0).sum(1)).ravel()
    calls=np.where((detected>=5)&(margin>=.03)&(top>=.15),names[ix],"uncertain")
    return calls,top,margin,detected
fold_rows=[];detail=[]
for unit,folds in [("capture",R.capture),("stage",R.stage)]:
    for group in sorted(set(folds)):
        held=np.flatnonzero(folds.to_numpy()==group);heldcaps=R.iloc[held].capture.unique()
        names,centroids,feat,_=fit(~np.isin(captures,heldcaps))
        calls,_,_,_=predict(x[held],feat,names,centroids)
        valid=calls!="uncertain";truth=R.label.to_numpy()[held];correct=calls==truth
        fold_rows.append([unit,group,len(held),len(feat),valid.mean(),correct.mean(),correct[valid].mean() if valid.any() else np.nan])
        tab=pd.DataFrame(dict(actual=truth,call=calls)).groupby(["actual","call"]).size()
        detail.extend((unit,group,actual,call,int(n)) for (actual,call),n in tab.items())
put(pd.DataFrame(fold_rows,columns=["unit","held_out","cells","features","coverage","accuracy_all","accuracy_called"]),"reference_validation")
put(pd.DataFrame(detail,columns=["unit","held_out","author_lineage","assigned","cells"]),"reference_confusions")
names,centroids,feat,features=fit(np.ones(len(labels),bool))
put(pd.DataFrame([(lab,genes[j],score) for lab,j,score in features],columns=["lineage","gene","specificity_score"]),"selected_features")
put(pd.DataFrame({"gene":genes,"eligible":elig,"selected":np.isin(np.arange(len(genes)),feat),
                  "outcome_held_out":[g.casefold() in OUTCOME_GENES for g in genes]}),"feature_overlap")
raw=data/"raw-csr";assert (raw/"complete").is_file()
arrays=[np.load(raw/(k+".npy"),mmap_mode="r") for k in ("data","indices","indptr")]
Q=sparse.csr_matrix(tuple(arrays),shape=tuple(json.loads((raw/"shape.json").read_text())),copy=False)
assert Q.shape[1]==len(qg)
calls,top,margin,detected=predict(Q,qi[feat],names,centroids)
pd.DataFrame({"row_index":np.arange(len(calls)),"lineage":calls,"score":top,
              "margin":margin,"detected_markers":detected}).to_csv(
                  data/("E01-no-globin-cell-calls.tsv.gz" if exclude_globin else "E01-cell-calls.tsv.gz"),sep="\t",index=False,float_format="%.6g")
# Open the per-animal design and old labels only now, after final predictions.
weights=summarize(data,design,put,calls,top,margin,detected,names,Q,qg)
metadata={"reference":"GSE184708","reference_sampled_cells":len(R),"reference_gene_rows":len(rg),"query_genes":len(qg),"eligible_shared_genes":int(elig.sum()),"shared_unambiguous_genes":len(genes),"selected_features":len(feat),"reference_captures":len(set(captures)),"query_cells":len(calls),"source_url":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184708","min_detected":5,"min_margin":.03,"min_correlation":.15,"common_depth_bin_weights":weights,"outcome_exclusion":sorted(OUTCOME_GENES),"query_scale":"log1p(CP10000), fractional levels in raw/X","source_sha256":{p.name:sha(p) for p in sorted(ref.glob("GSE*.gz"))}}
metadata["globin_hemoglobin_features_excluded"]=exclude_globin
(out/"method.json").write_text(json.dumps(metadata,indent=2,sort_keys=True)+"\n")
put(pd.read_csv(ref/"reference_sampling.tsv",sep="\t"),"reference_sampling")
print(json.dumps(metadata))
