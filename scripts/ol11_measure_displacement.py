"""Read endpoint displacements directly in two reruns of the archived OL-11 input."""
import argparse
import csv
import json
import subprocess
import zipfile
from pathlib import Path


def observe(executable, archive, output_dir):
    cases = {}
    with zipfile.ZipFile(archive) as inputs:
        for name in ('fine', 'with_settlement'):
            deck = inputs.read(name + '.i').decode()
            assert deck.count('[Postprocessors]') == 1
            deck = deck.replace('[Postprocessors]', """[Postprocessors]
  [bottom_u]
    type = PointValue
    variable = u
    point = '0 0 0'
  []""")
            input_path = output_dir / (name + '.i')
            input_path.write_text(deck)
            with (output_dir / (name + '.log')).open('w') as log:
                subprocess.run([executable, '-i', input_path.name, 'Outputs/file_base=' + name],
                               cwd=output_dir, stdout=log, stderr=subprocess.STDOUT, check=True)
            with (output_dir / (name + '.csv')).open() as csv_file:
                cases[name] = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(csv_file)
                               if float(row['time']) >= 0]
    fixed, moving = cases['fine'], cases['with_settlement']
    assert len(fixed) == len(moving) and fixed[0]['time'] == moving[0]['time'] == 0
    assert fixed[-1]['time'] == moving[-1]['time'] == 218
    def length_change(row, base):
        return (row['top_u'] - row['bottom_u']) - (base['top_u'] - base['bottom_u'])
    max_length_diff = 0
    for a, b in zip(fixed, moving):
        assert a['time'] == b['time']
        max_length_diff = max(max_length_diff, abs(length_change(a, fixed[0]) - length_change(b, moving[0])))
        assert abs(a['bottom_u']) < 1e-12
        assert abs(a['mag_mean']-b['mag_mean']) < 1e-4
    assert max_length_diff < 1e-11
    base, last = moving[0], moving[-1]
    top = 1e6*(base['top_u']-last['top_u'])
    bottom = 1e6*(base['bottom_u']-last['bottom_u'])
    summary = dict(time_points=len(moving), top_travel_um=top, imposed_base_travel_um=bottom,
                   mesh_shortening_um=-1e6*length_change(last, base),
                   max_difference_in_mesh_shortening_between_runs_um=1e6*max_length_diff)
    (output_dir/'displacement.json').write_text(json.dumps(summary, indent=2)+'\n')
    print('VIRTUAL EXTENSOMETER', json.dumps(summary), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('output_dir', type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    observe(args.executable.resolve(), args.archive, args.output_dir.resolve())
