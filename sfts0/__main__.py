import argparse,csv,json
from dataclasses import asdict,replace
from pathlib import Path
import numpy as np
from .model import Config,Plant
from .pulse import PulseBudget

def main():
    parser=argparse.ArgumentParser(description='SFTS-0 virtual laboratory: no hardware access')
    parser.add_argument('--out',default='results'); parser.add_argument('--duration',type=float,default=8.)
    args=parser.parse_args(); out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    base=Config(duration_s=args.duration)
    cases={'baseline':base,'null_coupling':replace(base,coupling_n_m=0),'diagnostic_off':replace(base,wfb_enabled=False),'phase_pi':replace(base,initial_phase_rad=np.pi),'fixed_control':replace(base,policy='fixed'),'adaptive_control':replace(base,policy='adaptive')}
    report={'status':'SIMULATION ONLY / NO NEW TRANSIT EFFECT','pulse_budget':PulseBudget().calculate(),'cases':{}}
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(9,4.6))
    for name,c in cases.items():
        data,metrics=Plant(c).run(); report['cases'][name]={'config':asdict(c),'metrics':metrics}
        with (out/f'{name}.csv').open('w',newline='') as f:
            w=csv.writer(f); w.writerow(data.keys()); w.writerows(zip(*data.values()))
        if name in ('baseline','null_coupling','fixed_control','adaptive_control'):
            ax.plot(data['time_s'],data['payload_displacement_m']*1e6,label=name)
    ax.set(xlabel='Time (s)',ylabel='Relative payload displacement (micrometers)',title='Conventional coupled-resonator model; not transit'); ax.legend(); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(out/'displacement.png',dpi=160); plt.close(fig)
    (out/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({k:v['metrics'] for k,v in report['cases'].items()},indent=2))
if __name__=='__main__': main()
