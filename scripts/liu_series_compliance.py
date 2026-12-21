"""Recover finite-rate dry span by adding a reversible series compliance.
Usage: python liu_series_compliance.py old_artifact_directory output.json
"""
import json
from pathlib import Path
import sys
from liu_joint_lag import arms

def calculate(prior):
    history=json.loads((prior/'donor_history.json').read_text())
    cyclic=json.loads((prior/'cycle_results.json').read_text())
    # OL-11 figure-3d dry return travel used by the archived cyclic driver.
    spans={'OL9':history['OL9']['dry_span_um'],'OL6':history['OL6']['dry_span_um'],'OL11':87.0113493064}
    out={}
    for name,span in spans.items():
        tau=cyclic[name]['applied_lag_min']
        unit_span,unit_gap=arms(tau,False)
        lag_compliance=(span-62.4)/60
        calculated=62.4+lag_compliance*unit_span
        out[name]={'dry_span_um':span,'dry_lag_span_um':calculated,
                   'dry_span_deficit_um':span-calculated,'dry_lag_width_um':lag_compliance*unit_gap}
    frac=(history['OL9']['observed_wet_span_um']-cyclic['OL9']['unloading_span_um'])/out['OL9']['dry_span_deficit_um']
    assert 0<frac<1
    for case in out.values():
        case['wet_series_compliance_um_per_MPa']=frac*case['dry_span_deficit_um']/60
    return {'wet_fraction_from_OL9':frac,'samples':out}
if __name__=='__main__':
    Path(sys.argv[2]).write_text(json.dumps(calculate(Path(sys.argv[1])),indent=2)+'\n')
