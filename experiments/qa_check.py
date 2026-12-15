import baseline as b
from benchmark import diagnostics
from spades_comparison import read_fasta,rc
from pathlib import Path
import pandas as pd
O=Path('qa_evidence');O.mkdir(exist_ok=True)
def inp(p):return read_fasta(p/'reference.fasta')[0],read_fasta(p/'reads.fasta')
a=[];d=[];c=[];l=[]
for p in sorted(Path('coverage_run').glob('cov_*_rep_*_seed_*')):
 _,cov,_,rep,_,seed=p.name.split('_'); dna,reads=inp(p);r=b.naive_overlap_assembly(reads);a.append(dict(coverage=int(cov),repeat=int(rep),seed=int(seed),exact=int(r['sequence']==dna),contigs=len(r['contigs'])))
f=pd.DataFrame(a);f.to_csv(O/'C2_greedy_coverage.csv',index=False);print(f.groupby(['coverage','repeat']).exact.sum().unstack(),flush=True)
for p in sorted(Path('full_run').glob('repeat_*_seed_*')):
 _,rep,_,seed=p.name.split('_');rep=int(rep);seed=int(seed);dna,reads=inp(p)
 for k in [29,30,31,55,61,71,77,81,91]:
  r=b.debruijn_assembly(reads,k=k);d.append(dict(repeat=rep,seed=seed,k=k,exact=int(r['sequence']==dna),contigs=len(r['contigs']),**diagnostics(reads,dna,k)))
 if rep>=60:
  for name,seqs in [('DBG55',b.debruijn_assembly(reads,k=55)['contigs']),('SPAdes55',read_fasta(p/'spades_55'/'contigs.fasta')),('SPAdesMulti',read_fasta(p/'spades_21_33_55'/'contigs.fasta'))]:
   unique=set();allpos=set();n=0
   for s in seqs:
    pos=set()
    for ss in {s,rc(s)}:
     i=dna.find(ss)
     while i>=0:pos.add(i);i=dna.find(ss,i+1)
    n+=bool(pos)
    for i in pos:allpos.update(range(i,i+len(s)))
    if len(pos)==1:
     i=next(iter(pos));unique.update(range(i,i+len(s)))
   c.append(dict(repeat=rep,seed=seed,method=name,contigs=len(seqs),longest_bp=max(map(len,seqs),default=0),exact_contigs=n,unique_full_contig_match_pct=len(unique)/10,all_full_contig_match_pct=len(allpos)/10))
 if rep in [60,80,120]:
  for L in [50,80,100,125,200]:
   rr=b.generate_reads(dna,20000//L,L,0,1000+seed-42)
   for name,r in [('Greedy',b.naive_overlap_assembly(rr)),('DBG31',b.debruijn_assembly(rr,k=31))]:l.append(dict(repeat=rep,seed=seed,read_length=L,read_count=len(rr),method=name,exact=int(r['sequence']==dna)))
f=pd.DataFrame(d);f.to_csv(O/'D1_team_k_sweep.csv',index=False);print(f.groupby(['repeat','k']).exact.sum().unstack(),flush=True)
f=pd.DataFrame(c);f.to_csv(O/'C3_partial_exact_contig_matches.csv',index=False);print(f.groupby('method').mean(numeric_only=True).round(2).to_string(),flush=True);print(f.groupby(['repeat','method'])[['contigs','longest_bp','unique_full_contig_match_pct','all_full_contig_match_pct']].mean().round(2).to_string(),flush=True)
f=pd.DataFrame(l);f.to_csv(O/'C1_team_read_length.csv',index=False);print(f.groupby(['repeat','method','read_length']).exact.sum().unstack(),flush=True)
