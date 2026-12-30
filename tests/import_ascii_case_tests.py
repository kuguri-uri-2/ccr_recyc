"""Isolated integration checks for the standalone ASCII importer (stdlib only).

Does not rebuild or change the reactor solver or the original reference cases.
Test artifacts are retained in a new directory under output/.
"""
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
IMPORTER = ROOT / 'build/ccr_import.exe'
MODEL = ROOT / 'build/ccr_model.exe'
SOURCE = ROOT / 'reference/hysys_v14/reactor_variables_flow120.var'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stream(path):
    fields, fractions = {}, {}
    target = fields
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        if line == '[mole_fractions]':
            target = fractions
            continue
        k, v = line.split(' = ', 1)
        target[k] = float(v)
    return fields, fractions


def run():
    env = os.environ.copy()
    env['PATH'] = r'C:\msys64\mingw64\bin;' + env.get('PATH', '')
    work = Path(tempfile.mkdtemp(prefix='ascii_import_tests_', dir=ROOT / 'output'))
    checks = []
    original = {p: sha(p) for p in (SOURCE, MODEL, ROOT / 'examples/ccr_section.txt')}

    def command(args, success=True):
        result = subprocess.run([str(a) for a in args], cwd=ROOT, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        checks.append({'command': [str(a) for a in args], 'returncode': result.returncode,
                       'expected_success': success, 'output': result.stdout})
        assert (result.returncode == 0) == success, result.stdout
        return result

    command([IMPORTER, '--help'])
    case = work / 'flow120 with spaces'
    command([IMPORTER, SOURCE, case])
    assert not (case / 'run.sh').exists()
    fields, y = stream(case / 'input.txt')
    expected_fields, expected_y = stream(ROOT / 'examples/reactor_inlet_flow120.txt')
    assert fields == expected_fields and y == expected_y
    assert sha(case / 'source.var') == sha(SOURCE) == sha(case / 'kinetics.var')
    settings = (case / 'settings.txt').read_text()
    assert 'pressure_model = load_dependent' in settings and '407.416792' not in settings
    reference, ref_y = stream(case / 'reference.txt')
    assert math.isclose(reference['molar_flow_kmol_h'], 2841.967526942, rel_tol=1e-12)
    assert ref_y['P13'] < 0 and len(ref_y) == 50
    command([MODEL, 'check-input', case / 'mechanism.mch', case / 'input.txt', case / 'input_check.txt'])
    before = sha(case / 'settings.txt')
    command([IMPORTER, SOURCE, case], success=False)
    assert sha(case / 'settings.txt') == before

    frozen = work / 'frozen'
    command([IMPORTER, SOURCE, frozen, '--frozen-kinetics'])
    assert sha(frozen / 'kinetics.var') == sha(ROOT / 'reference/hysys_v14/reactor_variables.var')

    source_text = SOURCE.read_text()
    rows = list(csv.reader(io.StringIO(source_text), quotechar="'", skipinitialspace=True))
    header = [s.strip().upper() for s in rows[0]]
    n, v, u = (header.index(k) for k in ('NAME', 'VALUE', 'UNITS'))

    def fixture(name, transform):
        path = work / (name + '.var')
        with path.open('w', newline='') as f:
            writer = csv.writer(f, quotechar="'", lineterminator='\n')
            writer.writerow(rows[0])
            for raw in rows[1:]:
                row = list(raw)
                changed = transform(row[n].strip(), row)
                if changed is not None:
                    writer.writerow(changed)
        return path

    def normalized(key, row):
        value = float(row[v])
        if key in ('RXR1.RXR.BLK.INLET_TEMP', 'RXR2.RXR.BLK.INLET_TEMP', 'RXR3.RXR.BLK.INLET_TEMP'):
            row[v], row[u] = format(value + 273.15, '.17g'), 'K'
        elif key == 'RXR1.RXR.BLK.INLET_PRES':
            row[v], row[u] = format(value * 1000, '.17g'), 'PA'
        elif key == 'RXR1.RXR.BLK.INLET_MOLES':
            row[v], row[u] = format(value * 3600, '.17g'), 'KMOL/HR'
        elif key.endswith('.RXR.BLK.PARTICLE_DENSITY'):
            row[v], row[u] = format(value * 1000, '.17g'), 'KG/M3'
        elif key.endswith('.RXR.BLK.VOID_FRACTION'):
            row[v], row[u] = format(value * 100, '.17g'), 'PERCENT'
        elif key.endswith('.RXOPER.BLK.CAT_WT'):
            row[v], row[u] = format(value / 1000, '.17g'), 'TONNE'
        elif key == 'CCR1.BLK.CAT_CIRC_RATE':
            row[v], row[u] = format(value * 3600, '.17g'), 'KG/HR'
        return row

    units_case = work / 'different_units'
    command([IMPORTER, fixture('different_units_source', normalized), units_case])
    f2, y2 = stream(units_case / 'input.txt')
    assert y2 == y
    assert all(math.isclose(fields[k], f2[k], rel_tol=1e-14, abs_tol=1e-12) for k in fields)

    def target_only(key, row):
        if key.startswith('RXR3.COKESPL.BLK.STRM_2_') and key.rsplit('_', 1)[-1] in ('TEMP', 'PRES', 'MOLES'):
            row[v] = str(float(row[v]) * 1.1)
        return row

    different_targets = work / 'different_targets'
    command([IMPORTER, fixture('different_targets_source', target_only), different_targets])
    assert (different_targets / 'settings.txt').read_bytes() == (case / 'settings.txt').read_bytes()
    assert (different_targets / 'input.txt').read_bytes() == (case / 'input.txt').read_bytes()
    assert (different_targets / 'reference.txt').read_bytes() != (case / 'reference.txt').read_bytes()

    def bad_unit(key, row):
        if key == 'RXR1.RXR.BLK.INLET_PRES':
            row[u] = 'KPAG'
        return row

    bad = work / 'bad_unit'
    command([IMPORTER, fixture('bad_unit_source', bad_unit), bad], success=False)
    assert not bad.exists()

    def missing_species(key, row):
        return None if key == 'RXR1.RXR.BLK.INLET_A14' else row

    command([IMPORTER, fixture('missing_species', missing_species), work / 'missing'], success=False)

    def negative(key, row):
        if key == 'RXR1.RXR.BLK.INLET_P13':
            row[v] = '-1e-12'
        return row

    command([IMPORTER, fixture('negative_source', negative), work / 'negative'], success=False)

    def unclosed(key, row):
        if key == 'RXR1.RXR.BLK.INLET_H2':
            row[v] = '0.5'
        return row

    command([IMPORTER, fixture('unclosed_source', unclosed), work / 'unclosed'], success=False)

    def unequal_density(key, row):
        if key == 'RXR2.RXR.BLK.PARTICLE_DENSITY':
            row[v] = '0.7'
        return row

    command([IMPORTER, fixture('unequal_density_source', unequal_density), work / 'unequal_density'], success=False)
    command([IMPORTER, ROOT / 'reference/hysys_v14/reactor_variables.var', work / 'binary'], success=False)
    command([IMPORTER, ROOT / 'reference/hysys_v14/reactor_variables_500C.var', work / 'no_units'], success=False)
    labels = ROOT / 'reference/hysys_v14/reactor_variables_520C.var'
    case500 = work / '500C'
    command([IMPORTER, ROOT / 'reference/hysys_v14/reactor_variables_500C.var', case500,
             '--units-reference', labels])
    assert stream(case500 / 'input.txt') == stream(ROOT / 'examples/reactor_inlet_500C.txt')
    assert (case500 / 'kinetics_units.var').exists()

    assert original == {p: sha(p) for p in original}
    (work / 'results.json').write_text(json.dumps({'all_passed': True, 'checks': checks}, indent=2) + '\n')
    print(f'Passed {len(checks)} importer and input-validation commands. Artifacts: {work}')


if __name__ == '__main__':
    run()
