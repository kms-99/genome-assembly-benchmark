import baseline as b
from spades_comparison import read_fasta
from pathlib import Path
import random,pandas as pd
rows=[]
for rep in [0,40,60]:
 for seed in range(42,47):
  p=Path('full_run')/f'repeat_{rep}_seed_{seed}';dna=read_fasta(p/'reference.fasta')[0];clean=read_fasta(p/'reads.fasta');rng=random.Random(9000+seed)
  plan=[[(rng.random(),rng.choice([v for v in 'ACGT' if v!=a])) for a in s] for s in clean]
  for e in [0,.001,.005,.01,.02,.05]:
   reads=[''.join(v if u<e else a for a,(u,v) in zip(s,pp)) for s,pp in zip(clean,plan)];n=sum(a!=z for s,t in zip(clean,reads) for a,z in zip(s,t))
   for name,r in [('Greedy',b.naive_overlap_assembly(reads)),('DBG31',b.debruijn_assembly(reads,k=31)),('DBG55',b.debruijn_assembly(reads,k=55))]:
    rows.append(dict(repeat=rep,seed=seed,error_rate=e,observed_errors=n,method=name,exact=int(r['sequence']==dna),contigs=len(r['contigs'])))
f=pd.DataFrame(rows);Path('qa_evidence').mkdir(exist_ok=True);f.to_csv('qa_evidence/A4_team_substitution_errors.csv',index=False);print(f.groupby(['method','error_rate']).exact.sum().unstack().to_string());print(f.groupby(['repeat','method','error_rate']).exact.sum().unstack().to_string())
