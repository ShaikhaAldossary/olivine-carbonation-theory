"""Compare every previously reported error on identical stress bands.
Arguments: new solver scores, previous published scores, destination JSON.
"""
import json
from pathlib import Path
import sys

def errors(record):
    for k,v in record.items():
        if k.endswith('_error_pct') or k.endswith('_mae_um'):
            yield '80-140',k,v
    for window,data in record['outside_scoring_window'].items():
        for k,v in data.items():
            if k.endswith('_mae_um'):
                yield window,k,v

def main():
    new,old,out=map(Path,sys.argv[1:])
    a,b=[json.loads(p.read_text()) for p in (new,old)]
    result=[]
    for name in ('OL6','OL11'):
        ref={(w,k):v for w,k,v in errors(b[name]['candidate'])}
        older={(w,k):v for w,k,v in errors(b[name]['previous'])}
        for window,k,v in errors(a[name]['candidate']):
            prev=ref.pop((window,k))
            result.append(dict(sample=name,window_MPa=window,metric=k,previous=prev,final=v,
                               oldest_cyclic=older[window,k],difference=v-prev))
        assert not ref
    failed=[r for r in result if r['difference']>1e-6]
    out.write_text(json.dumps(dict(tolerance=1e-6,metrics_checked=len(result),regressions=len(failed),
                                   comparisons=result),indent=2)+'\n')
    if failed:raise ValueError(failed)
if __name__=='__main__':main()
