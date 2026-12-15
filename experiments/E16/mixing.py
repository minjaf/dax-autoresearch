"""Scale check for admixture of whole-tissue RNA. These are model-based diagnostics."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from quantify import SAMPLES

root = Path(sys.argv[1])
data = pd.read_csv(root/"gene_tpm.tsv",sep="\t",index_col=0,keep_default_na=False)
x = data.loc[~data.name.duplicated(keep=False)].set_index("name")
exclude = {"Nr0b1","Gk","Gk2","Gykl1","Gk5","Tab3","Mageb4","Samt3","5430427O19Rik"}


def samples(tissue, group):
    return [s for s in SAMPLES if s.endswith("_"+tissue) and s.startswith(group)]


scores,markers = [],[]
for donor,recipient in [("t","ep"),("ep","t")]:
    d, r = x[samples(donor,"c")], x[samples(recipient,"c")]
    inv = x[samples(recipient,"d")]
    keep = (d.min(axis=1)>=250) & (r.max(axis=1)<0.01*d.min(axis=1))
    pool = d.loc[keep & ~d.index.isin(exclude)]
    panel = pool.median(axis=1).nlargest(20).index
    assert len(panel)==20
    for gene in panel:
        markers.append(dict(donor=donor,name=gene))
    # Credit all measured marker signal to donor, even if some is endogenous.
    # Require a donor at least as marker-rich as the least-rich whole-organ sample.
    minimum = x.loc[panel,samples(donor,"c")+samples(donor,"d")].sum().min()
    ratios = inv.loc[panel].sum()/minimum
    for gene in ("Nr0b1","Gk","Gk2","Gykl1","Gk5"):
        old,other = r.loc[gene].mean(), d.loc[gene].mean()
        now = inv.loc[gene].mean()
        required = (now-old)/(other-old) if abs(other-old)>0.1 else np.nan
        scores.append(dict(recipient=recipient, gene=gene, wt_tpm=old, inv_tpm=now,
                           donor_wt_tpm=other, required_fraction=required,
                           max_marker_fraction=ratios.max(), mean_marker_fraction=ratios.mean(),
                           min_donor_panel_tpm=minimum))
pd.DataFrame(markers).to_csv(root/"donor_markers.tsv",sep="\t",index=False)
pd.DataFrame(scores).to_csv(root/"mixing_scale.tsv",sep="\t",index=False)
print(pd.DataFrame(scores).round(5).to_string(index=False))
