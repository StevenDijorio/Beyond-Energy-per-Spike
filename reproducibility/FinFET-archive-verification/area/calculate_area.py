"""Recover transistor groups from the archived decks and calculate the area budget."""
import csv
from decimal import Decimal as D
from pathlib import Path
from zipfile import ZipFile
import argparse

parser = argparse.ArgumentParser(description=__doc__)
inputs = Path(__file__).resolve().parents[1] / 'inputs'
parser.add_argument('--archive', type=Path, help='Original full FinFET revision context ZIP')
parser.add_argument('--runs', type=Path, default=inputs/'evidence/engineering/runs')
parser.add_argument('--output', type=Path, default=Path(__file__).with_name('footprint.csv'))
args = parser.parse_args()
ARCHIVE, RUNS = args.archive, args.runs
root = 'evidence/phase3/REPRODUCTION_PACKAGE/'
designs = ('ah_finest', 'lif_finest', 'base_finest', 'ah_static')
if ARCHIVE:
    with ZipFile(ARCHIVE) as z:
        decks = {d: z.read(root+f'results/{d}/case.cir').decode() for d in designs}
        blocks = z.read(root+'netlists/blocks.inc').decode()
else:
    decks = {d: (inputs/root/'results'/d/'case.cir').read_text() for d in designs}
    blocks = (inputs/root/'netlists/blocks.inc').read_text()

def devices(netlist):
    return {s[0]:(s[-2][-1],int(s[-1].split('=')[1])) for line in netlist.splitlines() if line.startswith('N') and (s:=line.split())}

def inv(name):
    node = blocks.split('.subckt '+name+' ')[1].split('.ends')[0]
    fets = devices(node)
    return (fets['Np'][1], fets['Nn'][1])

def groups_from_deck(name, groups):
    seen = set()
    out = []
    fets = devices(decks[name].split('Vsense')[0])
    for names in groups:
        grouped = {'P':0,'N':0}
        for n in names.split():
            polarity, fins = fets[n]
            assert n not in seen and grouped[polarity] == 0
            seen.add(n)
            grouped[polarity] = fins
        out.append((grouped['P'],grouped['N']))
    assert seen == set(fets)
    return out

ah = groups_from_deck('ah_finest',['Npmos1 Nnmos4','Npmos2 Nnmos1','Nnmos2'])
lif = groups_from_deck('lif_finest',['Npmos5 Nnmos6','Npmos7 Nnmos8','Npmos2','Npmos1','Npmos3','Nnmos4'])
base = [inv(s.split()[-1]) for s in decks['base_finest'].split('Vsense')[0].splitlines() if s.startswith('X')]
base.append((0, devices(decks['base_finest'])['Nreset'][1]))
assert len(base) == 5
assert 'Xrx tx rxout rxsup receiver' in decks['ah_static']
rx = [inv(s.split()[-1]) for s in blocks.split('.subckt receiver ')[1].split('.ends')[0].splitlines() if s.startswith('X')]
assert rx == [inv('inv_lo'),inv('inv_restore')]
ac = [inv(s.split()[-1]) for s in decks['ah_finest'].split('Ccouple')[1].split('Cout')[0].splitlines() if s.startswith('X')]
assert rx == ac
fets5 = [s for s in decks['lif_finest'].splitlines() if s.startswith('C1 ') or s.startswith('C2 ')]
assert sum(D(s.split()[-1].rstrip('f')) for s in fets5) == D('.755')
assert 'Cfeedback mem tx 0.125f' in decks['ah_finest']
assert '.param timing_ff=0.3' in decks['base_finest'] and 'Ctiming mem 0 {timing_ff*1f}' in decks['base_finest']
assert all(s in decks['ah_finest'] for s in ['Ccouple tx gate 1f','Rfb sense gate 1meg','Rbias gate 0 1.0meg','Cout rxout 0 0.10f','Cwire tx 0 0.025f'])
ref_res_total = 2 * (D(1000000) / D('1.2')) * D('.018') * D('.036')
assert ref_res_total == 1080
rows = [
    ('AH TX',ah, D('.125'),0),
    ('Besrour LIF TX',lif,D('.755'),0),
    ('Conventional TX',base,D('.30'),0),
    ('Nominal static RX core',rx,D(0),0),
    ('Nominal AC RX core',ac,D(1),2),
    ('Common downstream load inverter', [inv('inv_restore')],D(0),0)
]
for n, folder in [(12,'ah_static_direct_12'),(24,'ah_static_direct_24'),(48,'ah_static_selected_fine')]:
    deck = (RUNS/folder/'case.cir').read_text()
    data = devices(deck)
    assert data['NstaticP'] == ('P',1) and data['NstaticN'] == ('N',n)
    assert 'Xrestore sense rxout rxsup inv_restore' in deck
    rows.append((f'Skewed static RX core P1/N{n}',[(1,n),inv('inv_restore')],D(0),0))
A = D('.054')*D('.270')
cols = 'block p_devices n_devices p_fin_sum n_fin_sum groups_as_Pfins_Nfins finger_columns modular_CPP modular_active_um2 intrinsic_cap_fF mim_overlap_um2 active_plus_mim_um2 two_resistors_divided_by_active_plus_mim resistor_track_um2 additive_proxy_including_R_um2 single_perimeter_CPP single_perimeter_active_plus_mim_um2'.split()
with args.output.open('w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(cols)
    for name, groups, cap, nres in rows:
        k = sum((max(x,y)+2)//3 for x,y in groups)
        ncols = k+2*len(groups)
        active = ncols*A
        passive = cap / D(43)
        budget = active + passive
        resistance = nres * ref_res_total / 2
        row = [name,sum(x>0 for x,y in groups),sum(y>0 for x,y in groups),sum(x for x,y in groups),sum(y for x,y in groups),' '.join(f'{x}/{y}' for x,y in groups),k,ncols,active,cap,passive,budget,ref_res_total/budget,resistance,budget+resistance,k+2,(k+2)*A+passive]
        w.writerow([str(v.quantize(D('0.000000000001')).normalize()) if isinstance(v,D) else v for v in row])
        print(name, k,ncols,active,f'{passive:.8f}',f'{budget:.8f}',f'{ref_res_total/budget:.6g}', f'{(k+2)*A+passive:.6f}')
