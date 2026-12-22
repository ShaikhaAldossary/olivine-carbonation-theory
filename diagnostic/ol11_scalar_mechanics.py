"""Scalar equilibrium reduction of the archived OL11 MOOSE deck.
Only for frozen history-law and hydraulic sensitivity; not a MOOSE execution.
"""
import csv,json,math,re,sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from ol11_hydraulic_audit import *
sys.path.insert(0,str(SNAP/'scripts'))
from run_liu_contact_memory import function_knots
from run_liu_brine import interp
DECK=(SNAP/'solved/OL11.i').read_text()
ROWS=read(SNAP/'solved/OL11.csv')

def fn(name,t):
 x,y=function_knots(DECK,name)
 return interp(x,y,t)
# Parameters exact in accepted input
C=7583329775.320907/114.7e9
E=5836565817.807515
JLOCK=.9801920232360661
ETA=558184899.0287354
HOLD_END=222.
MS=(128.2e9,80.5e9)
MG=(114.7e9,69.9e9)

def constitutive(J,p,m):
 fractions=(1-PHI-m*FO/(2*MAG*RHO),m/3000.)
 stress=-p
 for f,(K,G) in zip(fractions,[MS,MG]):
  x=C*math.log(J)
  for _ in range(8):
   q=(1-C)*p*math.exp(x)/K
   x-=(x+q-C*math.log(J))/(1+q)
  stress+=f*C/J*(G*(J*J-1)*J**(-2/3)*2/3+K*(math.log(J)-x)/(1-C))
 return stress

def reconstruct(mass_path):
 result=[]; prev_j=1.;prev_t=ROWS[0]['time']
 for old in ROWS:
  t=old['time'];m=mass_path(t);dt=t-prev_t
  total=-fn('load_func',t)
  pleft=fn('left_pressure',t);pright=fn('right_pressure',t)
  progress=fn('hold_progress',t)
  visc=ETA/dt if t>HOLD_END and dt>0 else 0
  def root(p):
   return brentq(lambda J:constitutive(J,p,m)+E*progress*(J-JLOCK)+visc*(J-prev_j)+total,.8,1.08,xtol=4e-15)
  points=[(1+z*math.sqrt(3/5))/2 for z in (-1,0,1)]
  js=[root(pleft+(pright-pleft)*z) for z in points]
  J=sum(v*w for v,w in zip(js,[5/18,4/9,5/18]))
  top=old['bottom_u']+H*(J-1)
  result.append(dict(old,top_u=top,mag_mean=m))
  prev_j,prev_t=J,t
 return result

def branches(rows,folder):
 folder.mkdir(parents=True,exist_ok=True)
 with (folder/'OL11.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 (folder/'OL11.i').write_text(DECK)
 xs,ys=function_knots(DECK,'load_func')
 raw={r['time']:r for r in rows};br=[]
 for p in range(80,141,2):
  u=[]
  for start,end in [(xs[-3],xs[-2]),(xs[-2],xs[-1])]:
   t=start+(end-start)*(p-(3.7 if start==xs[-3] else 240))/((240-3.7) if start==xs[-3] else (3.7-240))
   key=min(raw,key=lambda k:abs(k-t));assert abs(key-t)<1e-8
   u.append(-1e6*raw[key]['top_u']+1.04*p)
  br.append([p,*u,u[1]-u[0]])
 with (folder/'OL11_branches.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['effective_MPa','loading_um','return_um','width_um']);w.writerows(br)
 # OL6 is byte-identical existing output, not a new solve.
 for fnm in ('OL6.i','OL6.csv','OL6_branches.csv'):
  (folder/fnm).write_bytes((SNAP/'solved'/fnm).read_bytes())
 return br

def main():
 ts=np.array([r['time'] for r in ROWS if 0<=r['time']<=T])
 mbase,_=solve(ts,G0);new,_=solve(ts,gamma_new()[0])
 def path(m,t):return float(np.interp(t,ts,m,left=0,right=m[-1]))
 a=reconstruct(lambda t:path(mbase,t));b=reconstruct(lambda t:path(new,t))
 error=np.array([1e6*(x['top_u']-y['top_u']) for x,y in zip(a,ROWS)])
 print('maximum scalar baseline displacement error um',max(abs(error)))
 assert max(abs(error))<.003, (max(abs(error)),ROWS[int(np.argmax(abs(error)))])
 # Use same accepted measured baseline displacements plus the *computed*
 # delta, to eliminate the minute scalar quadrature difference.
 candidate=[dict(z,top_u=z['top_u']+(y['top_u']-x['top_u']),mag_mean=y['mag_mean']) for z,x,y in zip(ROWS,a,b)]
 B=branches(candidate,OUT/'scalar_candidate')
 r0,r1=[next(x for x in candidate if x['time']==t) for t in (0,T)]
 res={'scope':'Scalar sensitivity cross-checked against archived MOOSE displacement; frozen prescribed contact history and series displacement, no new solver claim',
 'max_baseline_displacement_error_um':float(max(abs(error))),
 'candidate_shortening_um':1e6*(r0['top_u']-r1['top_u']),
 'candidate_wet_span_um':B[-1][2]-B[0][2], 'candidate_median_loop_width_um':float(np.median([x[-1] for x in B])),
 'max_candidate_displacement_delta_um':max(abs(y['top_u']-x['top_u'])*1e6 for x,y in zip(a,b))}
 (OUT/'scalar_mechanics.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
if __name__=='__main__':main()
