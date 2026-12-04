#!/usr/bin/env python3
"""Generate and run controlled ngspice decks based on the archived study."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, asdict, replace
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parent
GRID = (.050, .075, .100, .125, .150, .200, .250, .300, .400, .500, .550, .600, .700, .850, 1.000)
CORNER_GRID = (.075, .125, .200, .300, .500, .700, 1.000)
FF_REFINEMENT = (.085,.090,.095,.100,.105,.110,.115,.120)
BIAS = (0, 25, 50, 75, 100, 125, 150)
TEMPLATES = dict(ah='ah_finest', lif='lif_finest', base='base_finest', ring='base_finest')
OBJECTS = dict(cm111='bsimcmg111_osdi03.osdi', cm111abi4='bsimcmg111_osdi04.osdi', cm107='bsimcmg107.osdi')
TRACE_VECTORS = 'v(tx) v(rxout) v(mem) v(sinkout) i(Vtx) i(Vrx) i(Vsink) i(Vsense) i(Vbias) v(gate) v(sense)'
RING = """* Three-stage current-starved ring. One fin per device.
Npaste pctrl nmref txsup txsup BSIMCMG_osdi_P nfin=1
Npdiode pctrl pctrl txsup txsup BSIMCMG_osdi_P nfin=1
Nnrefmirror pctrl nmref 0 0 BSIMCMG_osdi_N nfin=1
Nnref nmref nmref 0 0 BSIMCMG_osdi_N nfin=1
Istim txsup nmref 100n
"""
# Only the PMOS diode and the mirrored reference branch connect to pctrl.
RING = RING.replace('Npaste pctrl nmref txsup txsup BSIMCMG_osdi_P nfin=1\n','')
for i, (inp, out) in enumerate((('tx','mem'), ('mem','r2'), ('r2','tx')), 1):
    RING += f"""Nps{i} rp{i} pctrl txsup txsup BSIMCMG_osdi_P nfin=1
Np{i} {out} {inp} rp{i} txsup BSIMCMG_osdi_P nfin=1
Nn{i} {out} {inp} rn{i} 0 BSIMCMG_osdi_N nfin=1
Nns{i} rn{i} nmref 0 0 BSIMCMG_osdi_N nfin=1
"""
RING += 'Ctiming mem 0 {timing_ff*1f}\n.ic v(r2)=0.61 v(tx)=0\n'

@dataclass(frozen=True)
class Case:
    name: str
    arch: str = 'ah'
    cap: float = .125
    current: int = 100
    bias: int = 0
    template: str = ''
    link: str = 'rx'
    step: float = .3125
    duration: float = 25
    txrail: float = .61
    front: str = ''
    pshift: int = 0
    nshift: int = 0
    solver: str = '44'
    model: str = 'cm111'
    card: str = '111'
    assay: str = 'tran'
    model_registry: bool = False


def cache_bytes(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def archive_trace(path, array, header):
    raw = np.ascontiguousarray(array, dtype='<f8')
    bits = raw.view('<u8').copy()
    bits[1:] ^= bits[:-1]
    path.with_suffix('.xor').write_bytes(zlib.compress(bits.view('u1').T.copy().tobytes(), 3))
    path.with_suffix('.json').write_text(json.dumps(dict(
        shape=raw.shape, columns=header, sha256=hashlib.sha256(raw.tobytes()).hexdigest()))+'\n')


def load_trace(path):
    info = json.loads(path.with_suffix('.json').read_text())
    r, c = info['shape']
    bytes_ = zlib.decompress(path.with_suffix('.xor').read_bytes())
    words = np.frombuffer(bytes_, 'u1').reshape(c*8, r).T.copy().view('<u8')
    np.bitwise_xor.accumulate(words, axis=0, out=words)
    data = words.view('<f8')
    assert hashlib.sha256(data.tobytes()).hexdigest() == info['sha256']
    return data


def static_front(front):
    kind, n = front.rsplit('_', 1)
    if kind == 'direct':
        first = f'NstaticP sense tx rxsup rxsup BSIMCMG_osdi_P nfin=1\nNstaticN sense tx 0 0 BSIMCMG_osdi_N nfin={n}'
    else:
        stack = int(kind.removeprefix('stack'))
        nodes = ['rxsup', *[f'st{i}' for i in range(1, stack)], 'sense']
        first = '\n'.join(f'NstaticP{i} {d} 0 {s} rxsup BSIMCMG_osdi_P nfin=1'
                          for i, (s, d) in enumerate(zip(nodes, nodes[1:]), 1))
        first += f'\nNstaticN sense tx 0 0 BSIMCMG_osdi_N nfin={n}'
    return first + '\nXrestore sense rxout rxsup inv_restore'


def card(s):
    return '../../models/card'+s.card+'.sp'


def build(s):
    x = (ROOT / 'netlists/templates' / ((s.template or TEMPLATES[s.arch])+'.cir')).read_text()
    x = re.sub(r'^\.include ../../models/card\w+\.sp$', '.include '+card(s), x, flags=re.M)
    x = re.sub(r'^pre_osdi .*$', 'pre_osdi ../../models/'+OBJECTS[s.model], x, flags=re.M)
    x = re.sub(r'^\.param timing_ff=.*$', f'.param timing_ff={s.cap}', x, flags=re.M)
    x = re.sub(r'^(C1 mem 0 |Cfeedback mem tx )[\d.]+f$', rf'\g<1>{s.cap}f', x, flags=re.M)
    if s.arch == 'ring':
        topology=RING
        if s.front=='pstarve':
            topology=re.sub(r'^Nns\d .*\n','',topology,flags=re.M)
            topology=re.sub(r' rn\d 0 BSIMCMG_osdi_N',' 0 0 BSIMCMG_osdi_N',topology)
        x = re.sub(r'^Istim .*?^Ctiming .*?$\n',lambda _:topology,x,flags=re.M|re.S)
    x = re.sub(r'^(Istim .* )100n$', rf'\g<1>{s.current}n', x, flags=re.M)
    x = re.sub(r'^Vtx txsup 0 [\d.]+$', f'Vtx txsup 0 {s.txrail}', x, flags=re.M)
    if s.link == 'rx':
        x = x.replace('Rbias gate 0 1.0meg', 'Rbias gate vbias 1.0meg')
        offset_p = f'delvtrand={s.pshift/1000}' if s.pshift else ''
        offset_n = f'delvtrand={s.nshift/1000}' if s.nshift else ''
        x = x.replace('Xgain gate sense rxsup inv_lo',
                      f"NrxP sense gate rxsup rxsup BSIMCMG_osdi_P nfin=1 {offset_p}\n"
                      f"NrxN sense gate 0 0 BSIMCMG_osdi_N nfin=3 {offset_n}")
    if s.link == 'static':
        x = x.replace('Xrx tx rxout rxsup receiver', static_front(s.front))
        x = x.replace('Vsense disconnected 0 0','Vsense disconnected 0 0\nVgate gate 0 0')
    if s.link == 'none':
        x = re.sub(r'^Vsense .*?(?=^\.ic)', '''Vsense tx probe_end 0
Rprobe probe_end 0 1e20
Vout rxout 0 0
Vsk sinkout 0 0
Vgate gate 0 0
Vsensediag sense 0 0

''', x, flags=re.M|re.S)
    x = x.replace('.control',f'Vbias vbias 0 {s.bias/1000}\n.control')
    x = re.sub(r'^tran .*?^quit$',lambda _:(
        f'tran 0.04n {s.duration}n 0 {s.step}p UIC\n'
        f'wrdata trace.txt {TRACE_VECTORS}\n'
        + ('showmod\nshow\n' if s.model_registry else '')+'quit'),x,flags=re.M|re.S)
    if s.assay == 'dc':
        front = '''NrxP sense gate rxsup rxsup BSIMCMG_osdi_P nfin=1
NrxN sense gate 0 0 BSIMCMG_osdi_N nfin=3'''
        x = f'''* AC receiver DC operating point and local small signal gain
.include {card(s)}
.include ../../netlists/blocks.inc
.temp 27
.options reltol=1e-7 abstol=1e-15 vntol=1e-10
Vtx tx 0 DC 0 AC 1
Vrx rxsup 0 0.61
Vsink sinksupply 0 0.61
Vbias vbias 0 {s.bias/1000}
Ccouple tx gate 1f
Rfb sense gate 1meg
Rbias gate vbias 1meg
{front}
Xrest sense rxout rxsup inv_restore
Cout rxout 0 0.10f
Xsink rxout sinkout sinksupply inv_restore
Vprobe opengate 0 0
NopenP opensense opengate rxsup rxsup BSIMCMG_osdi_P nfin=1
NopenN opensense opengate 0 0 BSIMCMG_osdi_N nfin=3
.control
set osdi_enabled
pre_osdi ../../models/{OBJECTS[s.model]}
set wr_vecnames
set wr_singlescale
set numdgt=16
op
let biasgate = v(gate)
wrdata dc.txt v(gate) v(sense) v(rxout) v(sinkout) i(Vbias) i(Vrx) i(Vsink)
let minus = biasgate - 1e-6
let plus = biasgate + 1e-6
dc Vprobe $&minus $&plus 2e-6
wrdata gain.txt v(opengate) v(opensense)
ac lin 1 737.5Meg 737.5Meg
let gain_gate = mag(v(gate))
let gain_sense = mag(v(sense))
let gain_rxout = mag(v(rxout))
wrdata ac.txt gain_gate gain_sense gain_rxout
quit
.endc
.end
'''
        # The open-loop replica has a separate 0.61 V supply for metering.
        x=x.replace('Vprobe opengate 0 0','Vprobe opengate 0 0\nVopen opensup 0 0.61')
        x=x.replace('opensense opengate rxsup rxsup','opensense opengate opensup opensup')
    return x


def simulate(s, engines):
    run = ROOT / 'runs' / s.name
    if (run / 'status.json').exists():
        return
    run.mkdir(parents=True,exist_ok=False)
    deck = run / 'case.cir'
    deck.write_text(build(s))
    engine = engines[s.solver]
    meta = dict(asdict(s), volts=.61, duration_ns=s.duration, temp_C=27, step_ps=s.step,
                engine_sha256=cache_bytes(engine), card_sha256=cache_bytes(ROOT/'models'/('card'+s.card+'.sp')),
                object_sha256=cache_bytes(ROOT/'models'/OBJECTS[s.model]))
    (run/'case.json').write_text(json.dumps(meta,indent=2)+'\n')
    tick=time.monotonic()
    with (run/'spice.log').open('w') as log:
        try:
            result=subprocess.run([engine,'-b','-n',deck.name],cwd=run,stdout=log,stderr=subprocess.STDOUT,
                                  timeout=240,env={**os.environ,'OMP_THREAD_LIMIT':'1'})
            code=result.returncode
        except subprocess.TimeoutExpired:
            code=124
    log=(run/'spice.log').read_text()
    valid=code==0 and not re.search(r'aborted|Error:',log,re.I)
    files=['trace'] if s.assay=='tran' else ['dc','gain','ac']
    for stem in files:
        file=run/(stem+'.txt')
        if not file.exists():
            valid=False
            continue
        with file.open() as stream:
            columns=stream.readline().split()
            samples=np.loadtxt(stream,ndmin=2)
        valid &= np.isfinite(samples).all() and len(samples)>0
        if stem=='trace':
            valid &= np.all(np.diff(samples[:,0])>0) and np.isclose(samples[-1,0],s.duration*1e-9,rtol=1e-8,atol=0)
        archive_trace(run/stem,samples,columns)
        file.unlink()
    (run/'status.json').write_text(json.dumps(dict(complete=bool(valid),returncode=code,elapsed_s=time.monotonic()-tick))+'\n')
    print(s.name, 'complete' if valid else 'FAILED', flush=True)


def matrix(phase):
    if phase=='receivers':
        low=Case('low',arch='lif',cap=.555,txrail=.16,template='lif_pair_low_rx_0.15625')
        static=Case('static',link='static',template='ah_static')
        yield from (replace(low,name=f'low_bias_{v:03}',bias=v) for v in BIAS)
        fronts=[*(f'direct_{n}' for n in (3,6,12,24,48)),*(f'stack{k}_{n}' for k in (3,4) for n in (1,2,4))]
        yield from (replace(static,name=f'ah_static_{f}',front=f) for f in fronts)
        yield Case('lif_normal_reference',arch='lif',cap=.69,step=.15625,template='lif_pair_normal_rx_0.15625')
        yield Case('lif_low_standard',arch='lif',cap=.555,txrail=.16,step=.15625,template='lif_pair_low_rx_0.15625')
    elif phase=='selected_receivers':
        selection=json.loads((ROOT/'tables/receiver_selection.json').read_text())
        yield Case('low_swing_selected_fine',arch='lif',cap=.555,txrail=.16,step=.15625,
                   template='lif_pair_low_rx_0.15625',bias=selection['low']['bias'])
        yield Case('ah_static_selected_fine',link='static',step=.15625,template='ah_static',front=selection['static']['front'])
    elif phase=='grid':
        yield from (Case(f'grid_{a}_{c:.3f}',arch=a,cap=c,duration=35)
                    for a in TEMPLATES if a!='ring' for c in GRID)
    elif phase=='heldout':
        selection=json.loads((ROOT/'tables/grid_selection.json').read_text())
        for a,c in selection.items():
            for stim in (50,100,200):
                yield Case(f'frozen_{a}_{stim}',arch=a,cap=c,current=stim,duration=35,step=.15625 if stim==100 else .3125)
    elif phase=='compat':
        for solver in ('44','47'):
            for model,card_id in (('cm111','111'),('cm111abi4','111'),('cm107','107')):
                yield Case(f'compat_{solver}_{model}' + ('_retry' if model=='cm107' else ''),solver=solver,model=model,card=card_id)
    elif phase=='corners':
        candidates=(('solver47','47','cm111','111'),('ff','44','cm111','FF'),('ss','44','cm111','SS'))
        for label,solver,model,card_id in candidates:
            for a in ('ah','lif','base'):
                for c in CORNER_GRID:
                    yield Case(f'{label}_{a}_{c:.3f}',arch=a,cap=c,duration=35,solver=solver,model=model,card=card_id)
    elif phase=='ff_refine':
        yield from (Case(f'ff_refine_ah_{cap:.3f}',cap=cap,card='FF',duration=35) for cap in FF_REFINEMENT)
    elif phase=='model107':
        for a,c in (('ah',.125),('lif',.555),('base',.300)):
            for solver in ('44','47'):
                for model,card_id in (('cm111','111'),('cm107','107')):
                    yield Case(f'pair_{a}_{solver}_{model}',arch=a,cap=c,solver=solver,model=model,card=card_id)
    elif phase=='bias':
        for v in BIAS:
            yield Case(f'dc_bias_{v:03}_retry',bias=v,assay='dc')
            yield Case(f'ah_bias_{v:03}',bias=v)
    elif phase=='mismatch':
        yield from (Case(f'mismatch_p{p:+03}_n{n:+03}',pshift=p,nshift=n,duration=15)
                    for p in range(-40,41,10) for n in range(-40,41,10))
    elif phase=='card':
        for suffix in ('111','111clean','111sentinel','111active','FF','FFclean','FFsentinel','SS','SSclean','SSsentinel'):
            yield Case(f'card_audit_{suffix}',card=suffix,model_registry=True)
    elif phase=='ring':
        yield from (Case(f'ring_grid_{c:.3f}',arch='ring',cap=c,duration=35) for c in GRID)
    elif phase=='ring_repair':
        yield from (Case(f'ring_repair_{c:.3f}',arch='ring',cap=c,duration=35,front='pstarve') for c in GRID)
    elif phase=='ring_diagnostic':
        cap=json.loads((ROOT/'tables/ring_diagnostic_selection.json').read_text())['cap']
        for link in ('rx','none'):
            yield Case(f'ring_diagnostic_{link}',arch='ring',cap=cap,link=link,step=.15625,duration=35,front='pstarve')
    elif phase=='ring_selected':
        sel=json.loads((ROOT/'tables/ring_selection.json').read_text())
        for link in ('rx','none'):
            yield Case(f'ring_selected_{link}',arch='ring',cap=sel['cap'],link=link,step=.15625,duration=35,front=sel['front'])


def main():
    p=argparse.ArgumentParser()
    p.add_argument('phase',choices=['receivers','selected_receivers','grid','heldout','compat','corners','model107',
                                    'bias','mismatch','card','ring','ring_selected','ff_refine','ring_repair','ring_diagnostic'])
    p.add_argument('ng44',type=Path)
    p.add_argument('ng47',type=Path)
    p.add_argument('--jobs',type=int,default=6)
    a=p.parse_args()
    engines={'44':a.ng44.resolve(),'47':a.ng47.resolve()}
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        list(pool.map(lambda s: simulate(s,engines),matrix(a.phase)))


if __name__=='__main__':
    main()
