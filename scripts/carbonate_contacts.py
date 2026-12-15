"""Fixed state empirical test. Contact increment proportional to newly
observed bulk magnesite volume; OL-6 alone sets the proportionality.
All lengths SI, dry masses g, incremental external displacement in micrometres.
"""
import csv,json,sys
from pathlib import Path
from contact_transfer import AREA,SAMPLES,state,span,fit

def carbonate_volume(s):
    return .001*s.dry_g*s.mag/(3000*AREA*s.final_h)

def calibrate(frame=1.04,pre=94.43,post=84.91):
    s=SAMPLES['OL6']
    return (fit(post,state(s,True),frame)/fit(pre,state(s,False),frame)-1)/carbonate_volume(s)

def predict(s,beta,frame=1.04,pre=None):
    c=fit(s.before if pre is None else pre,state(s,False),frame)
    cp=c*(1+beta*carbonate_volume(s))
    return cp,span(cp,state(s,True),frame)

def main():
    beta=calibrate()
    results={}
    if len(sys.argv)>2:
        from run_ol11_minerals import run,PHASES
    for name,s in SAMPLES.items():
        cp,value=predict(s,beta)
        results[name]={'carbonate_volume_fraction':carbonate_volume(s),'contact':cp,'prediction_um':value}
        if len(sys.argv)>2:
            h,por,p,density,mag=state(s,True)
            PHASES['matrix']=(density,128.2e9,80.5e9)
            weights={'matrix':1-mag}
            if mag:weights['magnesite']=mag
            disp=run(name,cp,por,h,p,weights)
            assert abs(disp-value)<.002
            with open(name+'.csv') as f:
                for row in csv.DictReader(f):
                    if float(row['time']) in (7,8):
                        assert abs(AREA*1000*sum(float(row['mass_'+k]) for k in weights)-s.dry_g)<1e-5
            results[name]['moose_um']=disp
    out=dict(beta=beta,cases=results)
    print(json.dumps(out,indent=2))
    Path('carbonate_contacts.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
