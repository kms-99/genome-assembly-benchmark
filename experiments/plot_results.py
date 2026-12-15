from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
P=ROOT/'results/presentation'; Q=ROOT/'results/supplementary'; F=ROOT/'figures'
F.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
def save(fig,name):
 fig.tight_layout(); fig.savefig(F/name,dpi=170,bbox_inches='tight',facecolor='white'); plt.close(fig)
d=pd.read_csv(P/'scale.csv'); fig,ax=plt.subplots(figsize=(8,4.6))
for method,g in d.groupby('algorithm'):
 s=g.groupby('bp').ms.agg(['mean','std']); ax.errorbar(s.index,s['mean'],yerr=s['std'],marker='o',capsize=4,label=method)
ax.set(xlabel='Reference length (bp)',ylabel='Assembly time (ms, log scale)',yscale='log',title='Scaling on clean synthetic reads'); ax.grid(alpha=.22);ax.legend();save(fig,'01-runtime.png')
d=pd.read_csv(P/'repeat.csv'); a=d.pivot_table(index='k',columns='repeat_bp',values='exact',aggfunc='sum').sort_index();fig,ax=plt.subplots(figsize=(9,4.2)); im=ax.imshow(a,cmap='Blues',vmin=0,vmax=5,aspect='auto');ax.set_xticks(range(len(a.columns)),a.columns);ax.set_yticks(range(len(a.index)),['Greedy' if k==0 else f'DBG k={k}' for k in a.index]);ax.set(xlabel='Repeated segment length (bp)',title='Exact recovery: successes out of five seeds');
for i in range(a.shape[0]):
 for j in range(a.shape[1]): ax.text(j,i,f'{int(a.iloc[i,j])}/5',ha='center',va='center',color='white' if a.iloc[i,j]>=4 else 'black')
fig.colorbar(im,ax=ax,label='Exact recoveries');save(fig,'02-repeat-recovery.png')
d=pd.read_csv(P/'spades_repeat.csv'); s=d.groupby('method',sort=False).agg(exact=('exact','sum'),ms=('ms','mean')); fig,ax=plt.subplots(figsize=(9,4.5)); b=ax.bar(s.index,s.exact); ax.bar_label(b,labels=[f'{int(v)}/35' for v in s.exact],padding=3);ax.set_ylim(0,35);ax.set(ylabel='Exact recoveries / 35',title='Matched comparison at nominal 20× coverage');ax.tick_params(axis='x',rotation=22);save(fig,'03-spades-repeat.png')
d=pd.read_csv(P/'spades_coverage.csv'); d['success']=d.exact.fillna(0); s=d.groupby(['coverage_x','method']).success.sum().unstack(); fig,ax=plt.subplots(figsize=(8.5,4.6)); s.plot.bar(ax=ax,rot=0);ax.set(xlabel='Nominal coverage (×)',ylabel='Exact recoveries / 15 planned',ylim=(0,16),title='Multi-k helps at 10× in this test');ax.legend(loc='upper left');ax.grid(axis='y',alpha=.2);save(fig,'04-coverage.png')
a=d[d.method=='SPAdes multi-k']; s=a.groupby('coverage_x')[['missing_k21','missing_k33','missing_k55']].mean(); fig,ax=plt.subplots(figsize=(8,4.5));
for c in s: ax.plot(s.index,s[c],marker='o',label=c.replace('missing_k','k='))
ax.set(xlabel='Nominal coverage (×)',ylabel='Mean missing distinct reference k-mers',title='Large k requires more read support');ax.legend();ax.grid(alpha=.2);save(fig,'05-missing-kmers.png')
g=pd.read_csv(Q/'C2_greedy_coverage.csv').groupby('coverage').exact.sum(); coverage=d.groupby(['coverage_x','method']).success.sum().unstack(); fig,ax=plt.subplots(figsize=(8.5,4.6)); coverage.assign(Greedy=g).plot.bar(ax=ax,rot=0);ax.set(xlabel='Nominal coverage (×)',ylabel='Exact recoveries / 15 planned',ylim=(0,17),title='Supplementary Q&A: Greedy on archived inputs');ax.legend();ax.grid(axis='y',alpha=.2);save(fig,'06-qa-greedy.png')

# Additional figures for the individual technical article. All values are read
# from the archived CSVs, not simulated or manually entered.
d=pd.read_csv(P/'scale.csv'); fig,ax=plt.subplots(figsize=(8,4.5))
for method,g in d.dropna(subset=['kib']).groupby('algorithm'):
 ax.plot(g.bp,g.kib,marker='o',label=method)
ax.set(xlabel='Reference length (bp)',ylabel='Peak Python traced allocation (KiB)',title='Speed is not the same as memory efficiency');ax.legend();ax.grid(alpha=.2);save(fig,'07-memory.png')
d=pd.read_csv(P/'spades_coverage.csv');s=d[d.status=='ok'].pivot(index=['coverage_x','repeat_bp','seed'],columns='method',values='ms').dropna();fig,ax=plt.subplots(figsize=(8,4.5));means=s.groupby(level=0).mean();means.plot.bar(ax=ax,rot=0);ax.set(xlabel='Nominal coverage (×)',ylabel='Mean elapsed time (ms)',title='SPAdes runtime on jointly successful input pairs');ax.legend();ax.grid(axis='y',alpha=.2);save(fig,'08-paired-runtime.png')
d=pd.read_csv(Q/'C1_team_read_length.csv');s=d[d.method=='Greedy'].groupby(['repeat','read_length']).exact.sum().unstack(0);fig,ax=plt.subplots(figsize=(8,4.5));
for c in s:ax.plot(s.index,s[c],marker='o',label=f'Repeat {c} bp')
ax.set(xlabel='Read length (bp)',ylabel='Exact recoveries / 5',ylim=(-.2,5.4),title='Supplementary Q&A: read length at fixed nominal 20×');ax.legend();ax.grid(alpha=.2);save(fig,'09-qa-read-length.png')
d=pd.read_csv(Q/'A4_team_substitution_errors.csv');s=d.groupby(['error_rate','method']).exact.sum().unstack();fig,ax=plt.subplots(figsize=(8,4.5));s.index=[f'{x*100:g}%' for x in s.index];s.plot.bar(ax=ax,rot=0);ax.set(xlabel='Nominal substitution rate',ylabel='Exact recoveries / 15',ylim=(0,16),title='Supplementary Q&A: exact recovery under errors');ax.legend();ax.grid(axis='y',alpha=.2);save(fig,'10-qa-errors.png')
d=pd.read_csv(Q/'D1_team_k_sweep.csv');s=d.groupby(['repeat','k']).exact.sum().unstack(0);fig,ax=plt.subplots(figsize=(9,4.8));im=ax.imshow(s.T,aspect='auto',cmap='Blues',vmin=0,vmax=5);ax.set_xticks(range(len(s.index)),s.index);ax.set_yticks(range(len(s.columns)),s.columns);ax.set(xlabel='k-mer length (k)',ylabel='Repeat length (bp)',title='Supplementary Q&A: extended fixed-k DBG sweep');
for i in range(len(s.columns)):
 for j in range(len(s.index)):ax.text(j,i,f'{int(s.iloc[j,i])}/5',ha='center',va='center',color='white' if s.iloc[j,i]>=4 else 'black',fontsize=9)
fig.colorbar(im,ax=ax,label='Exact recoveries');save(fig,'11-qa-k-sweep.png')
