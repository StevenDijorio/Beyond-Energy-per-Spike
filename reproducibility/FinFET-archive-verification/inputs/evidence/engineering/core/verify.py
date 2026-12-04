"""Independent sample-state counter, plateau rates, and data consolidation."""
import csv,json
from pathlib import Path
import numpy as np
from analyze import analyze_case
ROOT=Path(__file__).resolve().parent

def events(t,v,hi,lo):
    # Enumerate crossings with discrete boolean transitions. Interpolate only at edges.
    high=np.asarray(v>=hi,dtype=np.int8)
    low=np.asarray(v<=lo,dtype=np.int8)
    rise=np.where(np.diff(high)==1)[0]
    fall=np.where(np.diff(high)==-1)[0]
    resets=np.where(np.diff(low)==1)[0]
    def at(i,level):
        return t[i]+(level-v[i])*(t[i+1]-t[i])/(v[i+1]-v[i])
    armed=v[0]<=lo
    end=-1
    seq=[]
    for i in rise:
        if i<=end: continue
        if not armed and not np.any(resets<i): continue
        f=fall[fall>=i]; rr=resets[resets>=i]
        start=at(i,hi)
        stop=at(int(rr[0]),lo) if len(rr) else np.inf
        width=at(int(f[0]),hi)-start if len(f) else np.inf
        end=int(rr[0]) if len(rr) else len(t)
        seq.append((start,width,stop))
    return seq

def save(path,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)

def checks(folder,r):
    m=json.loads((folder/'case.json').read_text())
    if r['status']!='complete':return {},[]
    d=np.load(folder/'trace.npz')['samples'];t,v,o=d[:,:3].T
    rail=m['volts']; txrail=m.get('txrail') or rail
    src=events(t,v,.2*txrail,.05*txrail);rx=events(t,o,.8*rail,.2*rail)
    left=5e-9;right=t[-1]-.25e-9
    out=[]
    for i,(s,w,end) in enumerate(src):
        if not left<=s<right or not np.isfinite(end):continue
        nxt=src[i+1][0] if i+1<len(src) else t[-1]
        cand=[e for e in rx if e[1]>=4e-12 and e[2]<=nxt and s<=e[0]<=min(nxt,s+100e-12)]
        near=min(rx,key=lambda e:abs(e[0]-s)) if rx else None
        out.append(dict(name=m['name'],launch_ns=s*1e9,accepted=int(len(cand)==1),rx_ns=cand[0][0]*1e9 if cand else '',nearest_80pct_latency_ps=(near[0]-s)*1e12 if near else '',nearest_width_ps=near[1]*1e12 if near else ''))
    total=sum(e['accepted'] for e in out)
    res=dict(independent_launches=len(out),independent_accepted=total if m['link']=='rx' else '',counts_agree=(len(out)==r['launch_count'] and (m['link']!='rx' or total==r['accepted'])))
    for lab,lower,upper in [('low',5.,12.49),('high',13.5,24.75)]:
        if m['mode']!='step':continue
        times=[e['rx_ns'] for e in out if e['accepted'] and lower<=e['rx_ns']<upper]
        res[lab+'_plateau_GHz']=1/np.mean(np.diff(times)) if len(times)>1 else ''
        res[lab+'_plateau_events']=len(times)
    # Check actual downstream switching at the loaded consumer, using inverted sink output.
    sink=events(t,rail-d[:,4],.8*rail,.2*rail)
    sink_pass=0
    for e in out:
        if e['accepted']:
            q=e['launch_ns']*1e-9
            nxt=next((s for s,w,end in src if s>q+1e-15),t[-1])
            sink_pass+=int(any(q<=a<=min(q+100e-12,nxt) and w>=4e-12 and end<=nxt for a,w,end in sink))
    res['accepted_with_sink_transition']=sink_pass if m['link']=='rx' else ''
    if (folder/'bias.npz').exists():
        b=np.load(folder/'bias.npz')['samples'];v=b[b[:,0]>=left,1]
        res['stim_terminal_min_V']=v.min();res['stim_terminal_max_V']=v.max()
    return res,out

def main():
    old=list(csv.DictReader((ROOT/'PRELIMINARY_RESULTS.csv').open()))
    for r in old:r['phase']='1 reference' if r['record_type']=='phase1_reanalysis' else '2'
    rows=[];all_events=[]
    for f in sorted((ROOT/'results').iterdir()):
        r=analyze_case(f)[0]
        independent,ev=checks(f,r)
        rows.append(dict(phase='3',**r,**independent));all_events.extend(ev)
    save(ROOT/'events.csv',all_events)
    save(ROOT.parent/'RESULTS_MASTER.csv',old+rows)
    print('new cases',len(rows),'disagreements',[(r['name'],r.get('status')) for r in rows if r.get('counts_agree')==False])
if __name__=='__main__': main()
