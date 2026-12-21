"""Build the 39-feature binary genomic profile used by the Kewan et al. (2023) random-forest
classifier (process_mds.R in github.com/ardadurmaz/mds_latent) for every row of mds_final.csv.
Missing values are set to 0, exactly as the authors did for their external validation cohort."""
import sys, pandas as pd, numpy as np
src, out = sys.argv[1], sys.argv[2]
k = pd.read_csv(src, na_values=['', '-', 'NA', 'NaN', '--', 'N/A', 'none', 'NULL'])
k.columns = [c.strip() for c in k.columns]
cyto = {'Normal':'Normal Karyotype','Complex':'Complex Karyotype','del(5)':'-5/del(5q)','del(7)':'-7/del(7q)',
        'del(17)':'-17/del(17p)','del(20)':'del(20q)','(+8)':'+8','del(Y)':'-Y','Other':'Other'}
single = ['ASXL1','CEBPA','CSF3R','CUX1','DDX41','DNMT3A','ETV6','EZH2','FLT3','GATA2','GNAS','JAK2','KIT',
          'NOTCH1','NPM1','PHF6','RUNX1','SETBP1','SF3B1','SRSF2','TET2','TP53','U2AF1','WT1','ZRSR2']
groups = {'BCOR.BCORL1':['BCOR','BCORL1'],'IDH1.IDH2':['IDH1','IDH2'],
          'NRAS.KRAS.PTPN11.NF1.CBL':['NRAS','KRAS','PTPN11','NF1','CBL'],
          'RAD21.SMC1A.SMC3.STAG2':['RAD21','SMC1A','SMC3','STAG2'],'CALR.MPL':['CALR','MPL']}
P = pd.DataFrame(index=k.index)
P['num'] = pd.to_numeric(k['ID number'], errors='coerce').astype(int)
raw = {}
for c, lab in cyto.items(): raw[lab] = pd.to_numeric(k[c], errors='coerce')
for g in single: raw[g] = pd.to_numeric(k[g], errors='coerce')
for lab, gs in groups.items():
    sub = k[gs].apply(pd.to_numeric, errors='coerce')
    raw[lab] = sub.sum(axis=1, min_count=1)
R = pd.DataFrame(raw)
P['n_missing_features'] = R.isna().sum(axis=1)
P['karyotype_missing'] = R[list(cyto.values())].isna().all(axis=1)
B = (R.fillna(0) > 0).astype(int)
P = pd.concat([P, B], axis=1)
feat = list(cyto.values()) + single + list(groups)
P['profile'] = B[feat].apply(lambda r: '|'.join([f for f, v in zip(feat, r) if v == 1]), axis=1)
P.to_csv(out, index=False)
print(P.shape, 'unique profiles:', P.profile.nunique(), 'karyotype missing:', int(P.karyotype_missing.sum()))
