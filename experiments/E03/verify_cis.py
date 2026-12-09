#!/usr/bin/env python3
"""Audit the exported WT gonad PCHi-C calls and overlap their anchors with WT ATAC peaks."""
import argparse
import bisect
import collections
import csv
import datetime
import gzip
import hashlib
import io
import os
from pathlib import Path
import re
import shutil
import urllib.request

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
CONTACTS = GEO + "GSE293nnn/GSE293342/suppl/GSE293342_Sertoli_Granulosa_chicago_5kb_"
ATAC = GEO + "GSE277nnn/GSE277646/suppl/GSE277646_E15.5_XY_Sox9-IRES-GFP_consensus_peaks_2rep.bed.gz"
URLS = {
    "extended": CONTACTS + "extended_baits_score5.txt.gz",
    "original": CONTACTS + "original_baits_score5.txt.gz",
    "atac": ATAC,
    "gencode": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz",
    "contact_metadata": GEO + "GSE293nnn/GSE293342/soft/GSE293342_family.soft.gz",
    "atac_metadata": GEO + "GSE277nnn/GSE277646/soft/GSE277646_family.soft.gz",
}
ALIASES = {"Gk": {"Gk","Gyk","D930012N15Rik"}, "Tasl": {"Tasl","Cxorf21","5430427O19Rik"}}
TARGETS = {"Nr0b1","Gk","Tasl","Wt1","Sox9"}
CELLS = {"Sertoli":"Sertolli","pre_granulosa":"Granulosa"}

def sha256(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()

def acquire(url, root):
    path=root/url.rsplit("/",1)[-1]
    if not path.exists():
        temp=path.with_suffix(".part")
        req=urllib.request.Request(url,headers={"User-Agent":"E03-public-research/1.0"})
        if "gencode.vM25" in url:
            # A few mirrors interrupt lengthy HTTPS transfers; verify each range before joining.
            from concurrent.futures import ThreadPoolExecutor
            from time import sleep
            with urllib.request.urlopen(urllib.request.Request(url,method="HEAD"),timeout=60) as head:
                size=int(head.headers["Content-Length"])
            chunk=256*1024
            def fetch(start):
                end=min(start+chunk,size)-1
                for attempt in range(5):
                    try:
                        q=urllib.request.Request(url+"?range="+str(start),headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"})
                        with urllib.request.urlopen(q,timeout=45) as src:
                            hdr=src.headers.get("Content-Range","")
                            data=src.read()
                        if hdr!=f"bytes {start}-{end}/{size}" or len(data)!=end-start+1:
                            raise IOError("Range header or byte count disagreed with request")
                        return data
                    except (OSError,ValueError):
                        if attempt==4:raise
                        sleep(1+attempt)
            with ThreadPoolExecutor(max_workers=6) as pool,temp.open("wb") as dst:
                for data in pool.map(fetch,range(0,size,chunk)):dst.write(data)
        else:
            with urllib.request.urlopen(req,timeout=150) as src, temp.open("wb") as dst:
                shutil.copyfileobj(src,dst)
        with gzip.open(temp,"rb") as gz:
            for _ in iter(lambda:gz.read(2**20),b""):
                pass
        os.replace(temp,path)
    return path

def table(path,header,rows):
    with path.open("w",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)

def chrom(s):return s.removeprefix("chr")
def norm(s):
    for target,names in ALIASES.items():
        if s in names:return target
    return s

def ref_annotation(path):
    genes={}; transcripts=collections.defaultdict(list)
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.startswith("#"):continue
            contig,_,kind,lo,hi,_,strand,_,attrs=line.rstrip().split("\t")
            if kind not in {"gene","transcript"}:continue
            a=dict(re.findall(r'(\S+) "([^"]+)"',attrs))
            symbol=norm(a["gene_name"])
            key=(chrom(contig),int(lo)-1,int(hi),strand)
            if kind=="gene":
                genes[symbol]=(key,a["gene_id"],a["gene_type"],a["gene_name"])
            elif symbol in TARGETS or contig=="chrX":
                tss=key[1] if strand=="+" else key[2]-1
                transcripts[symbol].append((tss,a["transcript_id"],a.get("transcript_name",".")))
    return genes,transcripts

def named(name):
    if name in {"","."}:return set()
    return {norm(re.sub(r"-[0-9]+$","",x)) for x in name.split(",")}

def tsv_records(path):
    with gzip.open(path,"rt") as f:
        yield from csv.DictReader(f,delimiter="\t")

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.inputs.mkdir(exist_ok=True,parents=True); args.output.mkdir(exist_ok=True,parents=True)
    paths={name:acquire(url,args.inputs) for name,url in URLS.items()}
    out=args.output
    now=datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat()
    table(out/"sources.tsv",["key","public_url","bytes","sha256","verified_utc"],
          [(k,URLS[k],p.stat().st_size,sha256(p),now) for k,p in paths.items()])

    genes,tx=ref_annotation(paths["gencode"])
    locus=[genes[x][0] for x in ("Nr0b1","Gk")]
    left=min(g[1] for g in locus);right=max(g[2] for g in locus)
    leftflank=[];rightflank=[]
    for sym,(loc,_,kind,_) in genes.items():
        c,s,e,d=loc
        if c!="X" or kind!="protein_coding" or sym in TARGETS:continue
        if e<=left:leftflank.append((left-e,sym))
        if s>=right:rightflank.append((s-right,sym))
    targets={k:"candidate" for k in ("Nr0b1","Gk","Tasl")}
    targets.update({"Wt1":"covered positive control","Sox9":"developmental control","Samt3":"intralocus original-mode scored bait"})
    targets[min(leftflank)[1]]="left flanking protein-coding gene"
    targets[min(rightflank)[1]]="right flanking protein-coding gene"
    closest=[]
    for r in tsv_records(paths["extended"]):
        if chrom(r["baitChr"])!="X":continue
        for symbol in named(r["baitName"]):
            if symbol in targets or symbol not in genes or genes[symbol][2]!="protein_coding":continue
            dist=max(left-int(r["baitEnd"]),int(r["baitStart"])-right,0)
            closest.append((dist,symbol))
    if closest:targets[min(closest)[1]]="nearest additional scored X bait to Nr0b1–Gk interval"
    anns=[]; sites=collections.defaultdict(dict)
    for sym,role in targets.items():
        if sym not in genes:raise ValueError(f"Missing verified annotation for {sym}")
        (c,s,e,strand),geneid,biotype,m25=genes[sym]
        for pos,tid,tname in sorted(set(tx[sym])):
            sites[c].setdefault(sym,set()).add(pos)
            anns.append([sym,role,m25,geneid,tid,tname,c,s,e,strand,pos])
    table(out/"transcript_tss.tsv",["symbol","selection","M25_symbol","gene_id","transcript_id","transcript_name",
          "chrom","gene_start0","gene_end0","strand","TSS0"],anns)

    # Use the interval prefix-max end for robust overlap queries even when peaks nest.
    peaks=collections.defaultdict(list)
    with gzip.open(paths["atac"],"rt") as f:
        for line in f:
            if line.startswith(("#","track","browser")):continue
            c,s,e,*_=line.split()
            peaks[chrom(c)].append((int(s),int(e)))
    indices={}
    for c,v in peaks.items():
        v.sort(); maxend=0; pref=[]
        for s,e in v:maxend=max(e,maxend);pref.append(maxend)
        indices[c]=([s for s,e in v],pref)
    def atac(c,s,e):
        if c not in indices:return []
        starts,pref=indices[c];end=bisect.bisect_left(starts,e);begin=bisect.bisect_right(pref,s,0,end)
        return [f"chr{c}:{l}-{r}" for l,r in peaks[c][begin:end] if l<e and r>s]
    def tsshits(c,s,e):
        return {gene for gene,locs in sites[c].items() if any(s<=pos<e for pos in locs)}
    locus_peaks=[(l,r) for l,r in peaks["X"] if l<right and r>left]
    table(out/"locus_atac.tsv",["chrom","peak_start0","peak_end0","Gk_Nr0b1_gene_span_start0","span_end0"],
          [["X",l,r,left,right] for l,r in locus_peaks])
    promoter_rows=[]
    for c,syms in sites.items():
        for sym,tsses in syms.items():
            for point in sorted(tsses):
                hits=atac(c,point,point+1)
                promoter_rows.append([sym,c,point,len(hits),",".join(hits) or "."])
    table(out/"promoter_atac.tsv",["gene","chrom","TSS0","overlapping_peaks","peak_bed_coordinates"],promoter_rows)

    details=[];counts={}; inventories=[]; boundaries=[]; local_rows=[]
    for mode in ("extended","original"):
        nr=0; baitchr=collections.Counter(); oechr=collections.Counter()
        all_baits=collections.defaultdict(set);all_oes=collections.defaultdict(set)
        accepted=collections.defaultdict(dict)
        nearest={}; overlap_anchors=set()
        for r in tsv_records(paths[mode]):
            nr+=1;bc=chrom(r["baitChr"]);oc=chrom(r["oeChr"])
            bs,be=int(r["baitStart"]),int(r["baitEnd"]);os_,oe=int(r["oeStart"]),int(r["oeEnd"])
            for side,c,s,e,ident,label in (("bait",bc,bs,be,r["baitID"],r["baitName"]),("other_end",oc,os_,oe,r["oeID"],r["oeName"])):
                if c!="X":continue
                gap=max(left-e,s-right,0)
                if s<right and e>left:overlap_anchors.add((side,ident))
                candidate=(gap,s,e,ident,label)
                if side not in nearest or candidate<nearest[side]:nearest[side]=candidate
            bnames=named(r["baitName"]) & targets.keys(); onames=named(r["oeName"]) & targets.keys()
            bh=tsshits(bc,bs,be);oh=tsshits(oc,os_,oe)
            # The alternative convention interprets the source as 1-based closed, start0=start-1.
            altb=tsshits(bc,bs-1,be);alto=tsshits(oc,os_-1,oe)
            if bh!=altb or oh!=alto: boundaries.append([mode,r["baitID"],r["oeID"],"TSS membership"])
            baitchr[bc]+=1;oechr[oc]+=1
            for gene in bnames|bh:all_baits[gene].add((bc,r["baitID"]))
            for gene in onames|oh:all_oes[gene].add((oc,r["oeID"]))
            for gene in bnames|bh|onames|oh:
                for cell,col in CELLS.items():
                    if float(r[col]) < 5:continue
                    pair=(bc,r["baitID"],oc,r["oeID"])
                    roles=[]
                    if gene in bnames|bh:roles.append(("bait",oc,os_,oe))
                    if gene in onames|oh:roles.append(("other_end",bc,bs,be))
                    role_names={role for role,*_ in roles}
                    hit_roles=set()
                    for role,c,s,e in roles:
                        pk=atac(c,s,e)
                        if pk:hit_roles.add(role)
                        if pk!=atac(c,s-1,e):boundaries.append([mode,r["baitID"],r["oeID"],"opposite-end ATAC"])
                        nm=gene in (bnames if role=="bait" else onames)
                        coord=gene in (bh if role=="bait" else oh)
                        details.append([mode,gene,cell,role,int(nm),int(coord),bc,bs,be,r["baitID"],r["baitName"],
                                        oc,os_,oe,r["oeID"],r["oeName"],r["dist"],r["Sertolli"],r["Granulosa"],
                                        "cis" if bc==oc else "trans",len(pk),",".join(pk) or "."])
                    d=accepted[gene,cell].setdefault(pair,[set(),set(),bc==oc])
                    d[0].update(role_names);d[1].update(hit_roles)
        for side,(gap,s,e,ident,label) in nearest.items():
            local_rows.append([mode,side,left,right,sum(role==side for role,id_ in overlap_anchors),gap,s,e,ident,label])
        for gene in targets:
            for cell in CELLS:
                calls=accepted[gene,cell]
                vals=calls.values()
                count=lambda role,idx:sum(role in v[idx] for v in vals)
                counts[mode,gene,cell]=[len(all_baits[gene]),len(all_oes[gene]),len(calls),
                   count("bait",0),count("other_end",0),sum(v[2] for v in vals),sum(not v[2] for v in vals),
                   count("bait",1),count("other_end",1)]
        for c in sorted(baitchr.keys()|oechr.keys()):
            inventories.append([mode,c,nr,baitchr[c],oechr[c]])
    table(out/"counts.tsv",["mode","gene","cell_type","bait_anchors_any_export_score","other_anchors_any_export_score",
       "unique_passing_pairs","as_bait","as_other_end","cis","trans","as_bait_opposite_ATAC","as_other_opposite_ATAC"],
       [list(key)+value for key,value in counts.items()])
    table(out/"pairs.tsv",["mode","gene","cell_type","query_role","named_for_gene","contains_transcript_TSS","bait_chr",
       "bait_start_raw","bait_end_raw","bait_id","bait_name","other_chr","other_start_raw","other_end_raw","other_id",
       "other_name","source_distance","Sertoli_score","granulosa_score","cis_trans","opposite_ATAC_count",
       "opposite_ATAC_peak_coordinates"],details)
    table(out/"locus_anchor_coverage.tsv",["mode","query_role","span_start0","span_end0","unique_overlapping_anchors","nearest_gap_bp","nearest_start_raw","nearest_end_raw","nearest_id","nearest_label"],local_rows)
    table(out/"export_coverage.tsv",["mode","chromosome","total_export_rows","as_bait_chr_rows","as_other_chr_rows"],inventories)
    table(out/"coordinate_sensitivity.tsv",["mode","bait_id","other_id","changed_metric"],sorted(set(tuple(x) for x in boundaries)))
    print("Summarized genes:",", ".join(targets),"; ATAC peaks:",sum(map(len,peaks.values())),
          "; sensitivity flags:",len(boundaries),"; passing pair-role records:",len(details))
if __name__=="__main__":main()

