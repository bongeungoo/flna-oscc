"""Recompute the values of Tables S2 and S3 (TCGA-HNSCC) from the deposited files.

Run from the repository root:  python scripts/tables/tables_S2_S3_tcga.py
Writes bulk_tcga/tables_S2_S3_values.csv. Requires pandas, numpy, scipy, statsmodels and lifelines.

Inputs
  bulk_tcga/Fig1D_cox_covariates.csv   one row per tumor with survival, FLNA expression and covariates
  bulk_tcga/tcga_ssgsea_scores.csv     ssGSEA scores of the three signatures
  bulk_tcga/Fig1D_cutoff_scan.csv      Cox models at every cutoff between the quartiles

Definitions follow the legends of Tables S2 and S3: FLNA-high is the stored median split (column
`group`); per-SD terms use expression or score standardized over the 519 tumors; adjusted survival
models include HPV status, age, sex and pathologic stage (III-IV versus I-II); the nodal model is
adjusted for HPV status, age and sex; nodal stage excludes NX and missing values; stage
associations of the median split use Fisher's exact test with the conditional maximum-likelihood
odds ratio and its exact confidence interval.
"""
import os
import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio

B = 'bulk_tcga'
d = pd.read_csv(os.path.join(B, 'Fig1D_cox_covariates.csv'))
d['hi'] = (d.group == 'high').astype(float)
d['stage34'] = (d.stage_group == 'III-IV').astype(float).where(d.stage_group.notna())
d['N'] = d.PATH_N_STAGE.map(lambda s: np.nan if pd.isna(s) or s == 'NX' else float(s != 'N0'))
COV = ['Age', 'Male', 'HPV_pos', 'stage34']
rows = []

def cox(df, cols, var, table, label, logrank=False):
    x = df[['time_mo', 'event'] + cols].dropna()
    s = CoxPHFitter().fit(x, 'time_mo', 'event').summary.loc[var]
    p = s['p']
    if logrank:
        h, l = x[x[var] == 1], x[x[var] == 0]
        p = logrank_test(h.time_mo, l.time_mo, h.event, l.event).p_value
    rows.append(dict(table=table, analysis=label, n=len(x), events=int(x.event.sum()),
                     estimate=s['exp(coef)'], lower=s['exp(coef) lower 95%'], upper=s['exp(coef) upper 95%'], P=p))

def fisher(df, y, table, label):
    x = df[[y, 'hi']].dropna(); tab = pd.crosstab(x.hi, x[y]).values
    o = odds_ratio(tab, kind='conditional'); ci = o.confidence_interval()
    rows.append(dict(table=table, analysis=label, n=len(x), events=np.nan, estimate=o.statistic,
                     lower=ci.low, upper=ci.high, P=fisher_exact(tab)[1]))

cc = d.dropna(subset=COV)
oc = d[d.oral_cavity == True]
# Table S2
cox(d, ['hi'], 'hi', 'S2', 'Overall survival, median split, full cohort (log-rank P)', logrank=True)
cox(cc, ['hi'], 'hi', 'S2', 'Overall survival, median split, complete covariate data')
cox(cc, ['hi'] + COV, 'hi', 'S2', 'Overall survival, median split, adjusted')
cox(d, ['exprZ'], 'exprZ', 'S2', 'Overall survival, continuous (per SD), full cohort')
cox(cc, ['exprZ'] + COV, 'exprZ', 'S2', 'Overall survival, continuous (per SD), adjusted')
cox(cc[cc.HPV_pos == 0], ['hi', 'Age', 'Male', 'stage34'], 'hi', 'S2', 'Overall survival, HPV-negative only, adjusted')
cox(oc, ['hi'], 'hi', 'S2', 'Overall survival, oral cavity only, median split (log-rank P)', logrank=True)   # 전체 코호트 중앙값 분할 행과 같은 검정
cox(oc.dropna(subset=COV), ['exprZ'] + COV, 'exprZ', 'S2', 'Overall survival, oral cavity only, continuous, adjusted')
fisher(d, 'N', 'S2', 'Nodal stage (N+ vs N0), median split')
x = d[['N', 'exprZ', 'HPV_pos', 'Age', 'Male']].dropna()
m = sm.Logit(x.N, sm.add_constant(x[['exprZ', 'HPV_pos', 'Age', 'Male']])).fit(disp=0)
ci = np.exp(m.conf_int().loc['exprZ'])
m0 = sm.Logit(x.N, sm.add_constant(x[['HPV_pos', 'Age', 'Male']])).fit(disp=0)
from scipy.stats import chi2
p_lr = chi2.sf(2 * (m.llf - m0.llf), 1)          # 표에 보고한 P 는 우도비 검정
rows.append(dict(table='S2', analysis='Nodal stage, continuous (per SD), adjusted (likelihood-ratio P)', n=len(x), events=np.nan,
                 estimate=np.exp(m.params.exprZ), lower=ci[0], upper=ci[1], P=p_lr))
fisher(d, 'T34', 'S2', 'Tumor stage (T3-4 vs T1-2), median split')
cox(cc, ['hi'] + COV, 'stage34', 'S2 legend', 'Stage term, adjusted model, full cohort')
cox(oc.dropna(subset=COV), ['exprZ'] + COV, 'stage34', 'S2 legend', 'Stage term, adjusted model, oral cavity')

# Table S3
cox(d, ['hi'], 'hi', 'S3', 'Median split (main analysis)')
q1, q3 = d.expr.quantile(.25), d.expr.quantile(.75)
qq = d[(d.expr <= q1) | (d.expr >= q3)].assign(top=lambda t: (t.expr >= q3).astype(float))
cox(qq, ['top'], 'top', 'S3', 'Top vs bottom quartile')
cs = pd.read_csv(os.path.join(B, 'Fig1D_cutoff_scan.csv'))
r = cs.loc[cs.p.idxmin()]
rows.append(dict(table='S3', analysis='Cutoff with the highest hazard ratio and smallest P value', n=int(r.n_high + r.n_low), events=int(d.event.sum()),
                 estimate=r.hr, lower=r.lo, upper=r.hi_, P=r.p))
med = cs.loc[(cs.n_high - int(d.hi.sum())).abs().idxmin()]
rows.append(dict(table='S3', analysis='All %d cutoffs: %% with HR > 1 / HR at the median cutoff / %% with P < 0.05' % len(cs),
                 n=len(d), events=int(d.event.sum()), estimate=med.hr, lower=100 * (cs.hr > 1).mean(),
                 upper=100 * (cs.p < 0.05).mean(), P=np.nan))
s = pd.read_csv(os.path.join(B, 'tcga_ssgsea_scores.csv'))
ds = d.merge(s, on='sample')
for sig, name in [('core_adhesion_12', 'Core adhesion signature'), ('KEGG_focal_adhesion', 'Focal adhesion signature'),
                  ('GO_regulation_of_cell_migration', 'Regulation of cell migration signature')]:
    x = ds.assign(z=(ds[sig] - ds[sig].mean()) / ds[sig].std(), zhi=(ds[sig] > ds[sig].median()).astype(float))
    cox(x, ['z'], 'z', 'S3', name + ', per SD')
    cox(x, ['zhi'], 'zhi', 'S3', name + ', median split')
    cox(x.dropna(subset=COV), ['z'] + COV, 'z', 'S3', name + ', adjusted')
    cox(x, ['z', 'exprZ'], 'z', 'S3', name + ', adjusted for FLNA')
    cox(x[x.oral_cavity == True], ['z'], 'z', 'S3', name + ', oral cavity, per SD')

out = pd.DataFrame(rows)
out.to_csv(os.path.join(B, 'tables_S2_S3_values.csv'), index=False)
print(out.round(4).to_string(index=False))
