"""Fixed OL-6 carbonate calibration, independent OL-7 post-reaction check.
Run with no arguments for the equilibrium calculation, or APP INPUT for MOOSE.
"""
import csv
import json
import sys
from pathlib import Path

from carbonate_contacts import calibrate, predict
from contact_transfer import Specimen, fit, span, state

FRAME = 1.04  # micrometres per MPa
DIGITIZATION = Path(__file__).with_name("ol7_digitization.json")


def main():
    traces = json.loads(DIGITIZATION.read_text())
    pre = traces["vacuum_right"]["span_um"]
    obs = traces["reacted_right"]["span_um"]
    s = Specimen(.257, .184, .004910, .004924, 3.691, .1357, pre)
    beta = calibrate()
    cp, pred_standard = predict(s, beta)
    post = state(s, True)
    pred = span(cp, post, FRAME, 165, 190)
    # A horizontal two-pixel shift at each endpoint in opposite directions.
    delta = 4 / 1.22
    uncertainty = []
    for target in (pre-delta, pre+delta):
        contact, _ = predict(s, beta, pre=target)
        uncertainty.append(span(contact, post, FRAME, 165, 190))
    app_um = FRAME * 25
    results = dict(beta=beta, pre_80_140_um=pre,
                   pre_contact=fit(pre, state(s, False), FRAME), post_contact=cp,
                   predicted_post_80_140_um=pred_standard, observed_post_165_190_um=obs,
                   predicted_post_165_190_um=pred, signed_difference_um=pred-obs,
                   external_relative_error_pct=100*abs(pred-obs)/obs,
                   frame_um=app_um, inferred_specimen_obs_um=obs-app_um,
                   predicted_specimen_um=pred-app_um,
                   observed_two_pixel_range_um=[obs-delta, obs+delta],
                   pre_pick_propagated_prediction_range_um=sorted(uncertainty))
    if len(sys.argv) == 3:
        from run_ol11_minerals import PHASES, run
        h, por, p, density, mag = post
        PHASES["matrix"] = (density, 128.2e9, 80.5e9)
        standard = run("OL7", cp, por, h, p, {"matrix": 1-mag, "magnesite": mag})
        with open("OL7.csv") as f:
            rows = {float(r["time"]):r for r in csv.DictReader(f)}
        top = []
        for t, effective in ((6.5, 190e6), (6.75, 165e6)):
            r = rows[t]
            assert abs(float(r["pressure_check"])-p) < 1
            assert abs(float(r["force"])-p-effective) < 10
            top.append(float(r["top_u"]))
        value = app_um + (top[1]-top[0])*1e6
        assert abs(pred-value) < .002 and abs(standard-pred_standard) < .002
        results.update(moose_post_165_190_um=value, moose_post_80_140_um=standard)
    output = json.dumps(results, indent=2)
    Path("ol7_transfer.json").write_text(output+"\n")
    print(output)


if __name__ == "__main__":
    main()
