"""Separate AI-assisted time-budget experiment using archived algorithms.
Run: python cutoff_demo.py. Child process wall-clock limit includes launch.
No timed-out trial is treated as a measured runtime or exact result.
"""
import csv, json, random, subprocess, sys, time, platform
from pathlib import Path
from benchmark import exhaustive
import baseline as b
HERE=Path(__file__).resolve().parent
METHODS={'Exhaustive':(exhaustive,{}),'Greedy':(b.naive_overlap_assembly,{'min_overlap':4}),'DBG':(b.debruijn_assembly,{'k':9})}
def worker(n, name):
    dna=''.join(random.Random(0).choices('ACGT',k=16+(n-1)*8))
    reads=[dna[i*8:i*8+16] for i in range(n)]
    random.Random(42).shuffle(reads)
    fn,kw=METHODS[name]
    t=time.perf_counter(); result=fn(reads,**kw); ms=(time.perf_counter()-t)*1000
    print(json.dumps({'assembly_ms':ms,'exact':int(result['sequence']==dna)}))
def main():
    rows=[]
    for n in [9,10,11,12]:
        for name in METHODS:
            row={'reads':n,'method':name,'trial':1,'budget_s':5,'status':'ok','assembly_ms':'','exact':''}
            try:
                c=subprocess.run([sys.executable,str(Path(__file__).resolve()),'worker',str(n),name],capture_output=True,text=True,timeout=5,check=True)
                row.update(json.loads(c.stdout))
            except subprocess.TimeoutExpired: row['status']='timeout'
            rows.append(row); print(row,flush=True)
        if any(r['reads']==n and r['method']=='Exhaustive' and r['status']=='timeout' for r in rows):break
    with (HERE/'cutoff_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (HERE/'cutoff_environment.txt').write_text(sys.version+'\n'+platform.platform()+'\nSingle run per input and method. 5 s child-process timeout includes launch; completed assembly_ms excludes launch.\n')
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='worker':worker(int(sys.argv[2]),sys.argv[3])
    else:main()
