#!/usr/bin/env python3
"""Render the component-energy plot and sampled crossing-window views."""
import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

EVIDENCE = Path(__file__).resolve().parents[1] / "FinFET-archive-verification" / "inputs" / "evidence"
sys.path.insert(0, str(EVIDENCE / "engineering"))
import summarize as s

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "axes.linewidth": .7})


def rail_figure(out):
    with (s.TABLES/'figure3_rail_breakdown.csv').open() as stream:
        table={(r['arch'],r['mode']):r for r in csv.DictReader(stream)}
    fig,ax=plt.subplots(figsize=(7.25,2.8),layout='constrained')
    types=['isolated','static','AC']
    rails=['tx','rx','sink']
    palette=['#243b56','#648bb2','#c38338']
    bars=[]
    for i,arch in enumerate(s.ARCHITECTURES):
        for j,mode in enumerate(types):
            x=i*3.8+j
            r=table[(arch,mode)]
            bars.append((x,mode))
            if not r['cycle_total_fJ']:
                ax.text(x,.2,r['accepts']+'/'+r['launches'],ha='center',va='bottom',fontsize=8)
                continue
            bottom=0.
            for rail,color in zip(rails,palette):
                value=float(r[f'cycle_{rail}_fJ'])
                ax.bar(x,value,bottom=bottom,width=.68,color=color,edgecolor='black',linewidth=.35)
                bottom+=value
        ax.text(i*3.8+1,-.21,['Axon–Hillock','Besrour LIF','Conventional'][i],
                ha='center',transform=ax.get_xaxis_transform(),fontsize=9)
    ax.set_xticks([x for x,_ in bars],[label for _,label in bars])
    ax.set_ylabel('Energy per cycle (fJ)')
    ax.set_ylim(0,11.1)
    ax.grid(axis='y',alpha=.2)
    ax.set_axisbelow(True)
    ax.legend([Rectangle((0,0),1,1,color=c) for c in palette],['Transmitter','Receiver','Load inverter'],
              ncols=3,frameon=False,loc='upper center',bbox_to_anchor=(.5,1.14))
    fig.savefig(out/'energy.pdf')
    plt.close(fig)


def waveform_figure(archive,out):
    names=('ah_static','ah_finest','ah_thermal_60','ah_thermal_85')
    titles=('(a) Static, 27 °C','(b) AC, 27 °C','(c) AC, 60 °C','(d) AC, 85 °C')
    colors=['#25262a','#a84315','#12588c']
    styles=['-','--','-.']
    fig,axes=plt.subplots(3,2,figsize=(7.25,5.45),layout='constrained')
    traces=[]
    for name in names:
        w=s.score.load_case(archive/'results'/name)
        d=w.data
        t=d[:,0]
        starts=[p.rise for p in w.pulses('tx',20) if 5e-9<p.rise<20e-9]
        ts=(t-starts[len(starts)//2])*1e12
        use=(ts>=-38)&(ts<=65)
        traces.append(np.column_stack([ts[use],d[use,1],d[use,2],.61-d[use,4]]))
    for i,(ax,record) in enumerate(zip(axes.flat,[*traces,*traces[2:]])):
        for signal,color,style in zip(record.T[1:],colors,styles):
            ax.plot(record[:,0],signal,color=color,linestyle=style,lw=1.3)
        ax.axvline(0,color='#666666',lw=.6,ls=':')
        ax.axhline(.488,color='#666666',lw=.6,ls=':')
        if i<4:
            ax.set_xlim(-23,49)
            ax.set_xticks(np.arange(-20,49,10))
            ax.set_ylim(-.02,.66)
            ax.set_title(titles[i],loc='left',fontsize=9)
        else:
            ax.set_xlim(-5,1.2 if i==4 else 1.5)
            ax.set_ylim(.448,.523)
            ax.set_title(('(e) 60 °C crossing detail','(f) 85 °C crossing detail')[i-4],loc='left',fontsize=9)
            ax.set_xlabel('Time from 20% launch (ps)')
        if i%2==0:
            ax.set_ylabel('Voltage (V)')
    handles=[plt.Line2D([],[],color=c,linestyle=l,lw=1.3) for c,l in zip(colors,styles)]
    axes[0,1].legend(handles,['Transmitter','Receiver','Inverted load'],frameon=False,
                     ncols=3,bbox_to_anchor=(1.,1.21),loc='lower right',fontsize=8)
    fig.savefig(out/'waveforms.pdf')
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    p=parser.parse_args()
    p.output.mkdir(exist_ok=True,parents=True)
    rail_figure(p.output)
    waveform_figure(EVIDENCE / 'phase3' / 'REPRODUCTION_PACKAGE', p.output)


if __name__=='__main__':
    main()
