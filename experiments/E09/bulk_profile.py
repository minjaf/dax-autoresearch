"""Gene-level, per-animal profiles from Kallisto abundance tables for the adult mouse series."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from quantify import SAMPLES


PANEL = {
    "locus": "Nr0b1 Gk 5430427O19Rik Tab3 Mageb4",
    "Sertoli": "Sox9 Amh Dhh Fshr Wt1 Gata4 Dmrt1 Cldn11 Inha",
    "Leydig": "Insl3 Lhcgr Cyp17a1 Hsd17b3 Hsd3b1",
    "steroid": "Star Cyp11a1 Nr5a1 Hsd3b1 Hsd3b6",
    "adrenal": "Cyp21a1 Cyp11b1 Cyp11b2 Mc2r Mrap Akr1c18",
    "receptor": "Ar Esr1 Esr2 Pgr Gper1",
    "spermatogonia": "Kit Zbtb16 Gfra1 Stra8 Dazl",
    "meiotic": "Sycp3 Dmc1 Sycp1 Spo11 Meiob",
    "spermatids": "Prm1 Prm2 Tnp1 Tnp2 Acrv1 Spem1",
    "motility": "CatSper1 CatSper2 CatSper3 CatSper4 Akap4 Gapdhs Ldhc Pgam2 Tekt2 Dnah1 Dnah17 Drc1",
    "epididymis": "Lcn5 Lcn8 Lcn9 Gpx5 Crisp1 Rnase10 Defb41 Gpx4",
    "clear_cells": "Foxi1 Atp6v1b1 Atp6v0a4 Car2",
    "blood": "Hba-a1 Hba-a2 Hbb-bs Hbb-bt Alas2",
    "glycerol": "Gk Gpd1 Gpd2 Gpat3 Lpin1 Aqp7 Aqp9",
    "immune": "Ptprc Adgre1 Cd68 Lyz2 C1qa Cd3d"
}


def read_all(features, folder):
    tx = pd.read_csv(features, sep="\t", names=["tx", "gene", "name", "biotype"], keep_default_na=False)
    assert tx.tx.is_unique and tx.groupby("gene").name.nunique().max() == 1
    counts, tpm, quality = {}, {}, []
    for sample in SAMPLES:
        root = folder / sample
        stats = json.loads((root / "validated.json").read_text())
        a = pd.read_csv(root / "abundance.tsv", sep="\t", keep_default_na=False)
        assert a.target_id.equals(tx.tx)
        assert np.isclose(a.tpm.sum(), 1e6, rtol=.0001)
        assert np.isclose(a.est_counts.sum(), stats["n_pseudoaligned"], rtol=.002)
        counts[sample] = a.est_counts.groupby(tx.gene).sum()
        tpm[sample] = a.tpm.groupby(tx.gene).sum()
        quality.append(dict(sample=sample, pairs=stats["n_processed"],
                            mapping=stats["n_pseudoaligned"]/stats["n_processed"],
                            detected=int((counts[sample]>=10).sum()),
                            top10=tpm[sample].nlargest(10).sum()/1e6))
    names = tx.drop_duplicates("gene").set_index("gene").name
    return (pd.DataFrame(tpm).join(names), pd.DataFrame(counts).join(names),
            pd.DataFrame(quality).set_index("sample"))


def compare(matrix, retain_degraded):
    # Each sample within a tissue represents one mouse. The same mouse can contribute other tissues.
    for tissue in ("ad", "ep", "t"):
        if not retain_degraded and tissue != "ad":
            continue
        names = [s for s in SAMPLES if s.endswith("_"+tissue) and (retain_degraded or s != "c5_ad")]
        x = matrix[names].to_numpy()
        y = np.log2(x+1)
        wt = np.array([s.startswith("c") for s in names])
        delta = y[:, ~wt].mean(1) - y[:, wt].mean(1)
        contrasts = y[:, ~wt, None] - y[:, None, wt]
        loo = []
        for i in range(len(names)):
            take = np.arange(len(names)) != i
            loo.append(y[:, ~wt & take].mean(1) - y[:, wt & take].mean(1))
        result = pd.DataFrame({"name":matrix.name, "wt_tpm":x[:, wt].mean(1),
                               "inv_tpm":x[:, ~wt].mean(1), "delta":delta,
                               "pair_up":(contrasts>0).sum(axis=(1,2)),
                               "pair_down":(contrasts<0).sum(axis=(1,2)),
                               "all_pairs":int(wt.sum()*(~wt).sum()),
                               "loo_min":np.min(loo,0), "loo_max":np.max(loo,0)})
        label = tissue if retain_degraded else "ad_excluding_degraded"
        yield label, result


def run(folder, features):
    tpm, counts, qc = read_all(features, folder)
    for key, table in (("gene_tpm", tpm), ("gene_counts", counts), ("qc", qc)):
        table.to_csv(folder / f"{key}.tsv", sep="\t")
    print(qc.round(4))
    # Verify transcript-to-gene mapping. Omit ambiguous case-insensitive names from marker lookup.
    symbols = tpm.name.str.lower()
    single = dict(zip(symbols[~symbols.duplicated(keep=False)], tpm.index[~symbols.duplicated(keep=False)]))
    panel = [(label, gene, single.get(gene.lower())) for label, genes in PANEL.items() for gene in genes.split()]
    print("Ambiguous/missing:", [g for _,g,key in panel if key is None])
    marker_summary = []
    for retain in (True,False):
        for tissue, effects in compare(tpm, retain):
            effects.to_csv(folder / f"effects_{tissue}.tsv", sep="\t")
            for label, gene, key in panel:
                if key:
                    marker_summary.append(dict(tissue=tissue, panel=label, **effects.loc[key].to_dict()))
    markers = pd.DataFrame(marker_summary)
    markers.to_csv(folder / "panel.tsv", sep="\t", index=False)
    print(markers[markers.panel.isin(["locus","steroid","adrenal"])].round(3).to_string(index=False))
    correlation = np.log2(tpm[SAMPLES]+1).corr()
    correlation.to_csv(folder / "correlation.tsv", sep="\t")
    near = (correlation-np.identity(len(SAMPLES))*2).idxmax()
    print("Nearest same tissue:",sum(i.split("_")[1]==s.split("_")[1] for i,s in near.items()))


if __name__ == "__main__":
    opts = argparse.ArgumentParser(description=__doc__)
    opts.add_argument("folder",type=Path)
    opts.add_argument("--features",type=Path,default=Path("features.tsv"))
    a=opts.parse_args()
    run(a.folder, a.features)
