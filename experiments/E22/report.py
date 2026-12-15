"""Only group summaries leave the private workspace."""
from pathlib import Path
from itertools import product
import csv
import json
import sys
from statistics import mean

GENES=['Gk','Nr0b1','Sox9','5430427O19Rik','Tab3','Wnt4']
STATES=['all','called','retained','called_not_retained','manual_support','manual_early',
        'manual_Leydig','manual_progenitor','support_gate','support_Amh_pos',
        'support_Amh_zero','interstitial_gate','steroid_gate','uncalled','uncalled_low']


def write(path,data):
    with open(path,'w') as out:
        w=csv.DictWriter(out,fieldnames=data[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def summarise(panels):
    rows=[]
    for mode,state in product(['filter_matrix','raw_matrix'],STATES):
        if mode=='filter_matrix' and state in ('uncalled','uncalled_low','called'):
            continue
        if mode=='raw_matrix' and state not in ('all','called','retained','uncalled','uncalled_low'):
            continue
        sources=[a.get(mode,{}) for a in panels]
        data=[s.get(state,{}) for s in sources]
        if not all(data):
            continue
        for g in GENES:
            row=dict(matrix=mode,state=state,gene=g,min_n=min(d['n'] for d in data))
            vals=[]
            for group,a in [('del',0),('wt',2)]:
                pair=data[a:a+2]
                missing=any(g in s['absent'] for s in sources[a:a+2])
                row[group+'_cells']=sum(d['n'] for d in pair)
                row[group+'_umis']=None if missing else sum(d.get(g,0) for d in pair)
                row[group+'_detected']=None if missing else sum(d.get(g+'_pos',0) for d in pair)
                cpm=[] if missing else [d.get(g,0)*1e6/d['umi'] for d in pair]
                row[group+'_mean_cpm']=round(mean(cpm),4) if cpm else None
                vals.append(cpm)
            row['del_higher']=row['del_lower']=None
            if all(vals):
                row['del_higher']=sum(a>b for a,b in product(*vals))
                row['del_lower']=sum(a<b for a,b in product(*vals))
            rows.append(row)
    return rows


def aligned(panels):
    rows=[]
    for g in GENES[:5]:
        if not all(g in p for p in panels):
            continue
        for group,ab in [('del',panels[:2]),('wt',panels[2:])]:
            for status in ['all_beads','translated','called','uncalled','unlinked']:
                if not all(status in p[g] for p in ab):
                    continue
                row=dict(gene=g,group=group,stage=status)
                for k in ['span_reads','assigned','NH1','NH1_q30','NH_gt1','pairs',
                          'strict','spliced','positive','missing_tags']:
                    row[k]=sum(p[g][status].get(k,0) for p in ab)
                rows.append(row)
    return rows


if __name__=='__main__':
    folders=[Path(p) for p in sys.argv[1:]]
    assert len(folders)==4 and len(set(folders))==4, 'two deletion and two control directories in that order'
    counts=[json.loads((p/'counts.json').read_text()) for p in folders]
    mapping=[json.loads((p/'alignments.json').read_text()) for p in folders]
    write('expression.tsv',summarise(counts))
    write('mapping.tsv',aligned(mapping))
