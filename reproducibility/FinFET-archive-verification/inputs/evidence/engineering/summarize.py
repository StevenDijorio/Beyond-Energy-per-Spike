#!/usr/bin/env python3
"""Score new and archived waveforms at the frozen operating contract."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

from experiment import CORNER_GRID, FF_REFINEMENT, ROOT, load_trace

sys.path.insert(0, str(ROOT/'core'))
import analyze
import score_followup as score
import verify

score.analyze = analyze
score.verify = verify
TABLES = ROOT/'tables'
TARGET = .7375
ARCHITECTURES = ('ah','lif','base')
CONTRACT = (80,4,20,100)


def dump(name, value):
    (TABLES/(name+'.json')).write_text(json.dumps(value,indent=2,default=lambda v:v.item())+'\n')


def write(name, rows):
    verify.save(TABLES/(name+'.csv'),rows)


def results():
    for p in sorted((ROOT/'runs').iterdir()):
        if (p/'status.json').exists():
            yield p


def case_data(path):
    meta = json.loads((path/'case.json').read_text())
    return meta,load_trace(path/'trace')


def rail_energy(t, p, a, b):
    return np.array([analyze.area(t, col, a, b)*1e15 for col in p.T])


def score_case(p):
    m=json.loads((p/'case.json').read_text())
    status=json.loads((p/'status.json').read_text())
    row={**m,**status}
    if not status['complete'] or m['assay']!='tran':
        return row
    _,d=case_data(p)
    w=score.Waveform(m,d[:,:9])
    t=d[:,0]
    limit=t[-1]-1e-9
    scored,_=w.score(CONTRACT,1000)
    clean=(scored['all_launches_accepted'] and not any(scored[k] for k in
          ('unmatched_qualified','unmatched_unqualified','ambiguous','unresolved_launch','unresolved_output')))
    launches=[x.rise for x in w.pulses('tx',20) if 5e-9<=x.rise<limit and score.complete(x)]
    pows=-d[:,[5,6,7,9]]*[m['txrail'],.61,.61,m['bias']/1000]
    window=rail_energy(t,pows,5e-9,limit)
    positive_bias=analyze.area(t,np.maximum(pows[:,3],0),5e-9,limit)*1e15
    labels=('tx','rx','sink','bias')
    row.update(scored, clean=bool(clean), rx_peak_V=float(d[(t>=5e-9)&(t<limit),2].max()),
               complete_launched_cycles=max(0,len(launches)-1),
               observed_step_ps=float(np.diff(t).max()*1e12),
               window_total_fJ=float(window.sum()), window_bias_draw_only_fJ=float(positive_bias),
               window_total_bias_draw_only_fJ=float(window[:3].sum()+positive_bias),
               window_fJ_per_accept=float(window.sum()/scored['accepted']) if scored['accepted'] else None,
               **{f'window_{tag}_fJ':float(e) for tag,e in zip(labels,window)})
    if len(launches)>1 and (clean or m['link']=='none'):
        a,b=launches[0],launches[-1]
        intervals=len(launches)-1
        cycle=rail_energy(t,pows,a,b)/intervals
        source_bias=analyze.area(t,np.maximum(pows[:,3],0),a,b)*1e15/intervals
        row.update(**{f'cycle_{tag}_fJ':float(e) for tag,e in zip(labels,cycle)},
                   cycle_bias_draw_only_fJ=float(source_bias),
                   cycle_system_fJ=float(cycle.sum()) if clean else None,
                   cycle_system_bias_draw_only_fJ=float(cycle[:3].sum()+source_bias) if clean else None,
                   isolated_fJ=float(cycle[0]) if m['link']=='none' else None)
    if m['link']=='static':
        row['input_stage_fins']=sum(int(n) for n in re.findall(r'^Nstatic.* nfin=(\d+)$',(p/'case.cir').read_text(),re.M))
    return row


def ranked_receiver(rows,stage):
    candidates=[r for r in rows if r['name'].startswith(stage) and 'accepted' in r]
    def quality(row):
        vals=(not row['clean'],-row['accepted'],row['unmatched_qualified']+row['unmatched_unqualified'])
        if stage=='low_bias_':
            lag=row.get('max_latency_ps')
            return (*vals,abs(lag-50) if lag is not None else math.inf,row['bias'])
        return (*vals,row['input_stage_fins'],row['front'])
    return min(candidates,key=quality)


def rate_select(rows,prefix):
    candidates=[r for r in rows if r['name'].startswith(prefix) and r.get('clean') and r['accepted']>=8
                and r['accepted_rate_GHz'] is not None]
    if not candidates:
        return None
    return min(candidates,key=lambda r:(abs(r['accepted_rate_GHz']-TARGET),r['cap']))


def interpolation(rows):
    output=[]
    for label,suite in [('TT/ng44','grid'),('TT/ng47','solver47'),('FF/ng44','ff'),('SS/ng44','ss')]:
        for a in ARCHITECTURES:
            trials={r['cap']:r for r in rows if r['name'].startswith(f'{suite}_{a}_')}
            grid=CORNER_GRID
            if suite=='ff' and a=='ah':
                trials.update({r['cap']:r for r in rows if r['name'].startswith('ff_refine_ah_')})
                grid=sorted([*grid,*FF_REFINEMENT])
            values=[trials.get(c,{}) for c in grid]
            clean=[r for r in values if r.get('clean') and r['accepted']>=8 and r.get('cycle_system_fJ') is not None]
            rates=[r['accepted_rate_GHz'] for r in clean if r.get('accepted_rate_GHz') is not None]
            row=dict(configuration=label,arch=a,target_GHz=TARGET,attempted=sum(bool(r) for r in values),
                     complete=sum(r.get('complete',False) for r in values),clean_points=len(clean),
                     clean_min_GHz=min(rates) if rates else None,clean_max_GHz=max(rates) if rates else None)
            pairs=[]
            for u,v in zip(values,values[1:]):
                if u not in clean or v not in clean:
                    continue
                ru,rv=u['accepted_rate_GHz'],v['accepted_rate_GHz']
                if ru != rv and min(ru,rv)<=TARGET<=max(ru,rv):
                    pairs.append((u,v))
            if not pairs:
                row['status']='no adjacent clean bracket'
            else:
                u,v=min(pairs,key=lambda z:sum(abs(r['accepted_rate_GHz']-TARGET) for r in z))
                ru,rv=u['accepted_rate_GHz'],v['accepted_rate_GHz']
                f=(TARGET-ru)/(rv-ru)
                row.update(status='interpolated',cap_1_fF=u['cap'],cap_2_fF=v['cap'],rate_1_GHz=ru,rate_2_GHz=rv,
                           cycle_1_fJ=u['cycle_system_fJ'],cycle_2_fJ=v['cycle_system_fJ'],
                           interpolated_fJ=u['cycle_system_fJ']+f*(v['cycle_system_fJ']-u['cycle_system_fJ']))
            output.append(row)
    return output


def dc_rows():
    rows=[]
    for p in results():
        m=json.loads((p/'case.json').read_text())
        if m['assay']!='dc':
            continue
        status=json.loads((p/'status.json').read_text())
        row=dict(case=p.name,bias_mV=m['bias'],complete=status['complete'])
        if status['complete']:
            dc=load_trace(p/'dc')[0]
            sweep=load_trace(p/'gain')
            ac=load_trace(p/'ac')[0]
            if len(sweep)!=2 or sweep[1,1]==sweep[0,1]:
                raise ValueError((p,sweep))
            row.update(gate_V=dc[1],sense_V=dc[2],rxout_V=dc[3],sinkout_V=dc[4],
                       bias_current_A=dc[5],receiver_current_A=dc[6],sink_current_A=dc[7],
                       dc_bias_source_power_W=-m['bias']/1000*dc[5],dc_rx_power_W=-.61*dc[6],
                       dc_sink_power_W=-.61*dc[7],dc_local_inverter_gain_V_per_V=(sweep[1,2]-sweep[0,2])/(sweep[1,1]-sweep[0,1]),
                       local_dc_probe_low_V=sweep[0,1],local_dc_probe_high_V=sweep[1,1],
                       ac_frequency_Hz=ac[0],ac_gate_V_per_V=ac[1],ac_sense_V_per_V=ac[2],ac_rxout_V_per_V=ac[3])
        rows.append(row)
    return rows


def archived_points(archive):
    nominal=[]
    for a in ARCHITECTURES:
        for mode,name in [('AC',f'{a}_finest'),('static',f'{a}_static'),('isolated',f'{a}_isolated')]:
            case=archive/'results'/name
            w=score.load_case(case)
            d=w.data
            t=d[:,0]
            orig=w.score(CONTRACT,250,energy=True)[0]
            pows=-d[:,5:8]*[w.tx_rail,w.rail,w.rail]
            r=dict(arch=a,mode=mode,case=name,accepts=orig['accepted'],launches=orig['launches'],
                   accepted_rate_GHz=orig['accepted_rate_GHz'])
            launches=[p.rise for p in w.pulses('tx',20) if 5e-9<=p.rise<t[-1]-250e-12 and score.complete(p)]
            if mode=='isolated' or orig['system_fJ_accepted_cycle'] is not None:
                vals=rail_energy(t,pows,launches[0],launches[-1])/(len(launches)-1)
                r.update(cycle_tx_fJ=vals[0],cycle_rx_fJ=vals[1],cycle_sink_fJ=vals[2],cycle_total_fJ=vals.sum())
            nominal.append(r)
    write('figure3_rail_breakdown',nominal)
    rows=[]
    thermal=['ah_finest','ah_thermal_60','ah_thermal_85','ah_v067','ah_0.68_rx','ah_wire','ah_alt']
    for name in thermal:
        w=score.load_case(archive/'results'/name)
        row=w.score(CONTRACT,250)[0]
        rows.append(row)
    write('table2_archived_rescore',rows)
    plateau=[]
    for a in ARCHITECTURES:
        name=f'{a}_slow_step_0.15625'
        w=score.load_case(archive/'results'/name)
        d=w.data
        t=d[:,0]
        # Use the original 0.25 ns guard for the step comparison.
        src=w.pulses('tx',20)
        out=w.pulses('rx',80)
        marks=score.pair(src,out,t[-1]-250e-12,t[-1],4,100)
        rises=[marks.pairs[i].rise for i in marks.qualified if i in marks.pairs]
        for tag,l,r in [('low',5,12.49),('high',13.5,24.75)]:
            times=[e*1e9 for e in rises if l*1e-9<=e<r*1e-9]
            intervals=np.diff(times)
            plateau.append(dict(case=name,arch=a,plateau=tag,timestamps_ns=' '.join(str(v) for v in times),
                                counts=len(times),intervals=len(intervals),intervals_ns=' '.join(str(v) for v in intervals),
                                rate_GHz=1/intervals.mean() if len(intervals) else None))
    write('plateau_rescore',plateau)


def card_rows():
    audit=[]
    for family in ('111','FF','SS'):
        baseline=None
        suffixes=('','clean','sentinel','active') if family=='111' else ('','clean','sentinel')
        for suffix in suffixes:
            path=ROOT/'runs'/f'card_audit_{family}{suffix}'
            if not (path/'trace.xor').exists():
                continue
            data=load_trace(path/'trace')
            if baseline is None:
                baseline=data
            matched=np.array_equal(baseline,data)
            warnings=[s for s in (path/'spice.log').read_text().splitlines() if 'unrecognized parameter' in s]
            audit.append(dict(case=path.name,exact_identity=matched,warning_count=len(warnings),
                              warnings=warnings,rows=len(data)))
    dump('card_audit',audit)
    warnings=[]
    for p in results():
        m=json.loads((p/'case.json').read_text())
        for line in (p/'spice.log').read_text().splitlines():
            if any(x in line.lower() for x in ('unrecognized parameter','unknown parameter','error:','osdi version')):
                warnings.append(dict(case=p.name,solver=m['solver'],object=m['model'],card=m['card'],warning=line))
    write('runtime_warnings',warnings)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('phase',choices=['receivers','grid','ring','final'])
    p.add_argument('--archive',type=Path)
    a=p.parse_args()
    subsets={'receivers':('low_bias_','ah_static_','lif_normal_reference','lif_low_standard'),
             'grid':('grid_',),'ring':('ring_grid_','ring_repair_')}
    rows=[score_case(d) for d in results() if a.phase=='final' or d.name.startswith(subsets[a.phase])]
    if a.phase=='receivers':
        write('receiver_screen',rows)
        dump('receiver_selection',dict(low=ranked_receiver(rows,'low_bias_'),static=ranked_receiver(rows,'ah_static_')))
    elif a.phase=='grid':
        picked={a:rate_select(rows,f'grid_{a}_') for a in ARCHITECTURES}
        if any(r is None for r in picked.values()):
            raise ValueError(picked)
        write('shared_grid',rows)
        dump('grid_selection',{a:r['cap'] for a,r in picked.items()})
    elif a.phase=='ring':
        write('ring_grid',rows)
        picked=rate_select(rows,'ring_grid_') or rate_select(rows,'ring_repair_')
        dump('ring_best_clean',picked)
        in_band=picked is not None and abs(picked['accepted_rate_GHz']/TARGET-1)<=.05
        dump('ring_selection',picked if in_band else None)
    else:
        write('all_transient_results',[r for r in rows if r['assay']=='tran'])
        for file,prefixes in [('receivers_final',('low_','ah_static_','lif_normal_','lif_low_')),
                              ('heldout_results',('frozen_','grid_')),('solver_model_pairs',('compat_','pair_','model107_')),
                              ('mismatch_results',('mismatch_',)),('bias_transients',('ah_bias_',)),('ring_results',('ring_',))]:
            write(file,[r for r in rows if r['name'].startswith(prefixes)])
        write('matched_rate_interpolation',interpolation(rows))
        write('bias_dc_gain',dc_rows())
        if a.archive:
            archived_points(a.archive)
        card_rows()


if __name__=='__main__':
    main()
