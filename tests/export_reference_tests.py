"""Isolated checks for ref_output.txt/report export; stdlib only."""
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / 'reference/hysys_v14'
EXE = ROOT / 'build/ccr_reference.exe'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_stream(path):
    fields, fractions = {}, {}
    target = fields
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        if line == '[mole_fractions]':
            target = fractions
        else:
            key, value = line.split(' = ', 1)
            target[key] = float(value)
    return fields, fractions


def read_report(path):
    top, beds = {}, []
    current = top
    for line in path.read_text().splitlines():
        if line.startswith('BED '):
            current = {'bed': int(line[4:])}
            beds.append(current)
        elif ' = ' in line:
            key, value = line.split(' = ', 1)
            try:
                current[key] = float(value)
            except ValueError:
                current[key] = value
    return top, beds


def main():
    work = Path(tempfile.mkdtemp(prefix='reference_export_tests_', dir=ROOT / 'output'))
    env = os.environ.copy()
    env['PATH'] = r'C:\msys64\mingw64\bin;' + env.get('PATH', '')
    protected = [ROOT / 'build/ccr_model.exe', ROOT / 'build/ccr_import.exe',
                 ROOT / 'examples/ccr_section.txt', REF / 'reactor_variables_flow120.var']
    hashes = {p: digest(p) for p in protected}
    checks = []

    def command(source, output, *options, success=True):
        args = [str(EXE), str(source), str(output), *map(str, options)]
        result = subprocess.run(args, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True)
        checks.append({'command': args, 'status': result.returncode, 'expected_success': success, 'stdout': result.stdout})
        assert (result.returncode == 0) == success, result.stdout
        return output

    benchmark = json.loads((REF / 'pressure_update_validation.json').read_text())
    for case in benchmark['cases']:
        source = ROOT / case['source']
        options = ['--units-reference', REF / 'reactor_variables_520C.var'] if case['case'] == '500C' else []
        dest = command(source, work / case['case'], *options)
        fields, fractions = read_stream(dest / 'ref_output.txt')
        top, beds = read_report(dest / 'ref_output.txt.report.txt')
        for key in ('temperature_C', 'pressure_kPa', 'molar_flow_kmol_h'):
            assert math.isclose(fields[key], case['reference'][key], rel_tol=1e-12, abs_tol=1e-9), key
        assert fractions == {c['species']: c['raw_reference_fraction'] for c in case['components']}
        for key in ('total_coke_kg_h', 'outlet_mass_kg_h'):
            assert math.isclose(top[key], case['reference'][key], rel_tol=1e-12, abs_tol=1e-8)
        assert len(beds) == 3 and len(fractions) == 50
        assert top['complete'] == 'N/A' and top['energy_residual_W'] == 'N/A'
        assert all(b['accepted_steps'] == b['material_complete'] == b['coc_converged'] == 'N/A' for b in beds)
        assert math.isclose(sum(b['new_coke_kg_h'] for b in beds), top['total_coke_kg_h'], rel_tol=1e-14)
        assert math.isclose(sum(b['heater_duty_W'] for b in beds), top['total_interstage_heater_duty_W'], rel_tol=1e-14)
        for b, expected in zip(beds, case['beds']):
            assert math.isclose(b['outlet_temperature_C'], expected['reference_outlet_temperature_C'], abs_tol=1e-9)
            assert math.isclose(b['inlet_pressure_kPa'], expected['reference_inlet_pressure_kPa'], abs_tol=1e-9)

    flow = work / 'flow120'
    f, y = read_stream(flow / 'ref_output.txt')
    assert y['P13'] < 0
    top, beds = read_report(flow / 'ref_output.txt.report.txt')
    assert top['outlet_trace_correction_applied'] == 0
    assert top['reference_composition_nonnegative_and_closed'] == 'false'
    assert math.isclose(top['raw_negative_outlet_fraction'], sum(-v for v in y.values() if v < 0), rel_tol=1e-15)
    lines = (flow / 'ref_output.txt.report.txt').read_text().splitlines()
    start = lines.index('FINAL COMPONENT FLOWS') + 2
    for row in lines[start:start + 50]:
        species, rate, _ = row.split('\t')
        assert math.isclose(float(rate), y[species]*f['molar_flow_kmol_h'], rel_tol=1e-15, abs_tol=1e-190)
    before = {p.name: digest(p) for p in flow.iterdir()}
    command(REF / 'reactor_variables_flow120.var', flow, success=False)
    assert before == {p.name: digest(p) for p in flow.iterdir()}
    one_exists = work / 'already_exists'
    one_exists.mkdir()
    (one_exists / 'ref_output.txt.report.txt').write_text('keep this report\n')
    command(REF / 'reactor_variables_flow120.var', one_exists, success=False)
    assert not (one_exists / 'ref_output.txt').exists()
    assert (one_exists / 'ref_output.txt.report.txt').read_text() == 'keep this report\n'

    source_text = (REF / 'reactor_variables_flow120.var').read_text()
    rows = list(csv.reader(io.StringIO(source_text), quotechar="'", skipinitialspace=True))
    headings = [s.strip().upper() for s in rows[0]]
    n, v, u = (headings.index(k) for k in ('NAME', 'VALUE', 'UNITS'))

    def fixture(name, transform):
        path = work / (name + '.var')
        with path.open('w', newline='') as out:
            writer = csv.writer(out, quotechar="'", lineterminator='\n')
            writer.writerow(rows[0])
            for raw in rows[1:]:
                row = list(raw)
                changed = transform(row[n].strip(), row)
                if changed is not None:
                    writer.writerow(changed)
        return path

    def alternate_units(key, row):
        number = float(row[v])
        if row[u].strip() == 'C':
            row[v], row[u] = format(number + 273.15, '.17g'), 'K'
        elif row[u].strip() == 'KPA':
            row[v], row[u] = format(number*1000, '.17g'), 'PA'
        elif key.endswith('COKESPL.BLK.STRM_2_MOLES'):
            row[v], row[u] = format(number/3600, '.17g'), 'KMOL/SEC'
        elif key.endswith('COKESPL.BLK.STRM_3_MASS'):
            row[v], row[u] = format(number*3600, '.17g'), 'KG/HR'
        elif key.endswith('COKESPL.BLK.STRM_2_MASS'):
            row[v], row[u] = format(number*1000, '.17g'), 'KG/HR'
        elif key.endswith('RXACT.BLK.COC1'):
            row[v], row[u] = format(number/100, '.17g'), 'FRACTION'
        elif key.endswith('RXHTR.BLK.HEAT_GAIN'):
            row[v], row[u] = format(number*1e6*1055.05585262/3600, '.17g'), 'W'
        return row

    alternate = command(fixture('alternate_units', alternate_units), work / 'spaces in output path')
    af, ay = read_stream(alternate / 'ref_output.txt')
    at, ab = read_report(alternate / 'ref_output.txt.report.txt')
    assert ay == y
    assert all(math.isclose(af[k], f[k], rel_tol=1e-14, abs_tol=1e-10) for k in f)
    for left, right in zip(ab, beds):
        for key in ('outlet_coc_wt_percent', 'new_coke_kg_h', 'heater_duty_W', 'outlet_temperature_C'):
            assert math.isclose(left[key], right[key], rel_tol=1e-14, abs_tol=1e-8), key

    def missing_required(key, row):
        return None if key == 'RXR3.COKESPL.BLK.STRM_2_A14' else row

    bad = work / 'missing_required'
    command(fixture('missing_required', missing_required), bad, success=False)
    assert not bad.exists()

    def bad_pressure(key, row):
        if key == 'RXR3.COKESPL.BLK.STRM_2_PRES':
            row[u] = 'KPAG'
        return row

    command(fixture('bad_pressure', bad_pressure), work / 'bad_pressure', success=False)

    def missing_optional(key, row):
        return None if key.endswith('RXHTR.BLK.HEAT_GAIN') else row

    missing = command(fixture('missing_optional', missing_optional), work / 'missing_optional')
    missing_top, missing_beds = read_report(missing / 'ref_output.txt.report.txt')
    assert missing_top['total_interstage_heater_duty_W'] == missing_beds[1]['heater_duty_W'] == 'N/A'
    # Real mycase2 failure: even unrelated exported variables may contain
    # signed subnormals; the smallest reference fraction must also survive.
    def subnormal(key, row):
        if key == 'RX2MIX.BLK.STRM_2_IP11':
            row[v] = '-1.792149020442e-318'
        elif key == 'RXR3.COKESPL.BLK.STRM_2_P13':
            row[v] = '-4.940656458412e-324'
        return row

    tiny = command(fixture('subnormal', subnormal), work / 'subnormal')
    _, tiny_y = read_stream(tiny / 'ref_output.txt')
    assert tiny_y['P13'] == -float.fromhex('0x0.0000000000001p-1022')
    command(REF / 'reactor_variables_500C.var', work / 'unconfirmed_units', success=False)
    assert hashes == {p: digest(p) for p in protected}
    (work / 'results.json').write_text(json.dumps({'all_passed': True, 'checks': checks}, indent=2) + '\n')
    print(f'Passed {len(checks)} reference export commands. Artifacts: {work}')


if __name__ == '__main__':
    main()
