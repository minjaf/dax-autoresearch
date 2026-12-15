"""Private per-mouse count summaries, raw droplet background and state controls."""
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import sys

GENES = ['Gk','Nr0b1','Sox9','5430427O19Rik','Tab3','Wnt4','Amh','Dhh','Ptgds','Dmrt1','Tbp']
LOOKUP = {'sertoli cells':'manual_support','early sertoli cells':'manual_early',
          'Leydig cells':'manual_Leydig',
          'gonadal steroidogenic progenitor, gonad/mesonephros border-derived':'manual_progenitor'}


def labels(path):
    with open(path) as src:
        out = defaultdict(dict)
        for r in csv.DictReader(src, delimiter='\t'):
            bc = r['_index'].rsplit('_',1)[0]
            assert bc not in out[r['mouse']]
            out[r['mouse']][bc] = r['celltype_manual']
    return out


def states(d):
    def hits(s):
        return sum(int(d[k])>0 for k in s.split())
    support=hits('Amh Dhh Ptgds Fgf9 Sox8')
    somatic=hits('Gata4 Wt1 Nr5a1')
    inter=hits('Tcf21 Col1a1 Pdgfra Nr2f2')
    steroid=hits('Cyp17a1 Star Cyp11a1 Insl3 Hsd3b1')
    if support>=2 and somatic and inter<2 and steroid<2:
        yield 'support_gate'
        yield 'support_Amh_pos' if int(d['Amh']) else 'support_Amh_zero'
    if inter>=2 and steroid<2 and support<2:
        yield 'interstitial_gate'
    if steroid>=2 and support<2:
        yield 'steroid_gate'


def collapse(folder,manual):
    calls={l.strip() for l in gzip.open(folder/'filter_matrix/barcodes.tsv.gz','rt')}
    assert set(manual)<=calls
    all_rows={}
    for typ in ['filter_matrix','raw_matrix']:
        directory=folder/typ
        path=directory/'selected.tsv'
        if not path.exists():
            continue
        features={l.strip().split('\t')[0] for l in gzip.open(directory/'features.tsv.gz','rt')}
        counts=defaultdict(Counter)
        keep={}
        with open(path) as src:
            rd=csv.reader(src,delimiter='\t')
            header=next(rd)
            idx=[header.index(g) for g in GENES]
            for row in rd:
                bc=row[0]
                umi=int(row[1])
                targets=[int(row[i]) for i in idx]
                selected=bc in calls
                keys=['all']
                if selected:
                    keys.append('called')
                    keep[bc]=tuple([umi]+targets)
                    if bc in manual:
                        keys.append('retained')
                        if manual[bc] in LOOKUP:
                            keys.append(LOOKUP[manual[bc]])
                    else:
                        keys.append('called_not_retained')
                    keys.extend(states(dict(zip(header,row))))
                else:
                    keys.append('uncalled')
                    if 1<=umi<=10:
                        keys.append('uncalled_low')
                for k in keys:
                    c=counts[k]
                    c['n']+=1
                    c['umi']+=umi
                    for g,v in zip(GENES,targets):
                        if v:
                            c[g]+=v
                            c[g+'_pos']+=1
        if typ=='filter_matrix':
            assert set(keep)==calls
            filtered=keep
        else:
            assert set(keep)==calls
            diffs=Counter()
            for bc,x in keep.items():
                for i,key in enumerate(['umi']+GENES):
                    if x[i]!=filtered[bc][i]:
                        diffs[key]+=1
            print(folder,'differences among called',dict(diffs),flush=True)
        all_rows[typ] = {k:dict(c) for k,c in counts.items()}
        all_rows[typ]['absent'] = sorted(set(GENES)-features)
    return all_rows


if __name__=='__main__':
    annotation=labels(sys.argv[1])
    for sample in sys.argv[2:]:
        x=collapse(Path(sample),annotation[sample])
        if x:
            Path(sample,'counts.json').write_text(json.dumps(x))
            print(sample, list(x), flush=True)
