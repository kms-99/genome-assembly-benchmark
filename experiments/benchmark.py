"""Re-run benchmarks on supplied baseline. Diagnostics outside timing."""
import baseline as b
import csv,itertools,random,time,tracemalloc,platform,sys,math
from collections import defaultdict
from pathlib import Path
D=Path(__file__).resolve().parent

def save(name,rows):
 with open(D/name,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def bench(fn,reads,dna,mem=True,**kw):
 t=time.perf_counter();r=fn(reads,**kw);ms=(time.perf_counter()-t)*1000
 peak=None
 if mem:
  tracemalloc.start();fn(reads,**kw);_,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
 return dict(ms=ms,kib=peak/1024 if peak is not None else '',exact=int(r['sequence']==dna),accuracy=b.accuracy(dna,r['sequence']),contigs=len(r['contigs']))
def diagnostics(reads,dna,k):
 g,nodes,indeg,outdeg,_=b.build_debruijn_graph(reads,k);adj=defaultdict(list)
 for u,vs in g.items():
  for v in vs:adj[u].append(v);adj[v].append(u)
 seen=set();components=0
 for u in nodes:
  if u in seen:continue
  components+=1;seen.add(u);stack=[u]
  while stack:
   for v in adj[stack.pop()]:
    if v not in seen:seen.add(v);stack.append(v)
 observed={r[i:i+k] for r in reads for i in range(len(r)-k+1)};truth={dna[i:i+k] for i in range(len(dna)-k+1)}
 return dict(components=components,branches=sum(indeg[v]>1 or outdeg[v]>1 for v in nodes),missing_kmers=len(truth-observed),distinct_edges=sum(outdeg.values()))
def exhaustive(reads):
 n=len(reads);ov=[[b.overlap_len(a,c,1) if i!=j else 0 for j,c in enumerate(reads)] for i,a in enumerate(reads)]
 best=-1;order=None
 for p in itertools.permutations(range(n)):
  score=sum(ov[a][c] for a,c in zip(p,p[1:]))
  if score>best:best=score;order=p
 return {'sequence':reads[order[0]]+''.join(reads[c][ov[a][c]:] for a,c in zip(order,order[1:]))}
def main():
 rows=[]
 for n in [4,6,7,8,9]:
  dna=''.join(random.Random(0).choices('ACGT',k=16+(n-1)*8));reads=[dna[i*8:i*8+16] for i in range(n)];random.Random(42).shuffle(reads)
  for name,fn,kw in [('Exhaustive',exhaustive,{}),('Greedy',b.naive_overlap_assembly,{'min_overlap':4}),('DBG',b.debruijn_assembly,{'k':9})]:
   for t in range(3):
    start=time.perf_counter();r=fn(reads,**kw);ms=(time.perf_counter()-start)*1000
    rows.append(dict(reads=n,algorithm=name,trial=t,ms=ms,exact=int(r['sequence']==dna)))
 save('exhaustive.csv',rows);print('exhaustive done',flush=True)
 rows=[]
 for rep in [0,20,40,60,80,120,150]:
  for t in range(5):
   dna=b.build_virtual_dna(1000,rep,4 if rep else 0,42+t);reads=b.generate_reads(dna,200,100,0,1000+t)
   for k in [31,51,71,91]:
    rows.append(dict(repeat_bp=rep,k=k,trial=t,**bench(b.debruijn_assembly,reads,dna,k=k),**diagnostics(reads,dna,k)))
   rows.append(dict(repeat_bp=rep,k=0,trial=t,**bench(b.naive_overlap_assembly,reads,dna),components='',branches='',missing_kmers='',distinct_edges=''))
  print('repeat',rep,flush=True)
 save('repeat.csv',rows)
 rows=[]
 for length in [500,1000,2000,5000,10000]:
  for t in range(3):
   dna=b.build_virtual_dna(length,seed=42+t);reads=b.generate_reads(dna,20*length//100,100,0,1000+t)
   for name,fn,kw in [('Greedy',b.naive_overlap_assembly,{}),('DBG',b.debruijn_assembly,{'k':31})]:
    rows.append(dict(bp=length,reads=len(reads),trial=t,algorithm=name,**bench(fn,reads,dna,mem=t==0,**kw)))
  print('scale',length,flush=True)
 save('scale.csv',rows)
 (D/'environment.txt').write_text(f'Python {sys.version}\n{platform.platform()}\nTiming: perf_counter, assembly only; peak tracemalloc from separate rerun; scale memory first seed only, repeat memory every seed.\n')
if __name__=='__main__': main()
