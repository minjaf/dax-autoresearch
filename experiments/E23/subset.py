"""Early marker-stratified sensitivity from per-library endpoint sets."""
import csv, sys
from pathlib import Path
# Import definitions only, keeping the base analysis independent.
from barcode import markers, regions, genes, donor_map, read, base, windows, Counter,defaultdict,barcode_expected

with open('subset_raw.tsv','w') as out:
    cw=csv.writer(out,delimiter='\t',lineterminator='\n')
    cw.writerow('sex donor library subset region anchor n n_region n_anchor O E'.split())
    for row in csv.DictReader(open(base/'donors.tsv'),delimiter='\t'):
        if not row['stage'].startswith('CS'):continue
        sid=row['sid'];dep=Counter();hits=defaultdict(set)
        for x,y,bc in read(base/(sid+'.locus.tsv.gz')):
            inside=False
            for key,(a,b) in windows.items():
                if x<b and y>a:
                    inside=True
                    if a<=x<b or a<=y-1<b:hits[key].add(bc)
            if not inside:dep[bc]+=1
        bars={bc for bc,z in dep.items() if z>=5}
        for gene,pos in markers.items():
            hits[gene]={bc for x,y,bc in read(base/(sid+'.'+gene+'.tsv.gz')) if pos-1000<=x<pos+1000 or pos-1000<=y-1<pos+1000}
        for label,eligible in [('both',bars & hits['SOX9'] & hits['AMH']),('FOXL2',bars & hits['FOXL2'])]:
            for region in regions:
                if '_C' in region:continue
                for anchor in genes:
                    o,e,_=barcode_expected(eligible,hits[region],hits[anchor],dep)
                    cw.writerow([row['karyotype'],donor_map.get(sid,sid),sid,label,region,anchor,len(eligible),len(eligible & hits[region]),len(eligible & hits[anchor]),o,round(e,6)])
