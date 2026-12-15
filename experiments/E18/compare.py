"""Direct within-donor equal-width flank tests and fragment-end check."""
import pandas as pd
q=pd.read_csv('gonad_donors.tsv',sep='\t')
k=q.pivot(index=['phase','karyotype','representative_library'],columns='region',values='overlap_fragment_count')
z=q.pivot(index=['phase','karyotype','representative_library'],columns='region',values='endpoints')
rows=[]
for (ph,sex),sub in k.groupby(level=[0,1]):
    end=z.loc[sub.index]
    for a in ['106675','106679','106680','pair']:
        b,c=(a+'_left',a+'_right') if a!='pair' else ('prior','next')
        rows.append((ph,sex,a,len(sub),(sub[a]>sub[[b,c]].max(axis=1)).sum(),
                     (end[a]>end[[b,c]].max(axis=1)).sum(),
                     (sub[a]/sub[[b,c]].mean(axis=1)).median(),(end[a]/end[[b,c]].mean(axis=1)).median()))
pd.DataFrame(rows,columns='phase sex region donors higher_than_both end_higher_than_both median_fold_over_mean_flank median_end_fold_over_mean_flank'.split()).to_csv('flanks.tsv',sep='\t',index=False,float_format='%.4g')
