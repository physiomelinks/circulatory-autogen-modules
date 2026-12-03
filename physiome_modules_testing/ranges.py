"""
Parameter ranges a module version has been tested and validated over, and a check of a system
model's parameter values against them.

    tested range     the range each parameter is varied over by verification_test_BC and the
                     joint risk analysis: bc_sweep.ranges in <module_type>_<version>_verification_config.json,
                     or bc_sweep.factors x the nominal (default parameterisation) value
    validated spread the values at which the version matched data in a passing validation
                     test of any of its parameterisations (published parameter intervals and calibrated values)

    python -m physiome_modules_testing.ranges check --module-array sys_module_array.json --parameters sys_parameters.json
        lists each value as inside / outside the tested range and the validated spread, with
        the estimated failure risk near the values (from `make risk`)
"""
import argparse
import sys

from physiome_modules_testing import checks
from physiome_modules_testing.library import version_index


def tested_range(component, param):
    """(lo, hi, log) the parameter is varied over in the sweep and the risk analysis, or None."""
    sweep = component.spec.get('bc_sweep') or {}
    if param.variable_name in (sweep.get('exclude') or []) or param.is_todo:
        return None
    r = (sweep.get('ranges') or {}).get(param.variable_name)
    if isinstance(r, dict) and 'values' in r:
        lo, hi, log = min(map(float, r['values'])), max(map(float, r['values'])), False
    elif isinstance(r, dict):
        lo, hi, log = float(r['min']), float(r['max']), r.get('scale') == 'log'
    elif r is not None:
        lo, hi, log = float(r[0]), float(r[1]), False
    else:
        nominal = param.float_value
        if nominal == 0:
            return None
        factors = [float(f) for f in sweep.get('factors', [0.5, 2.0])]
        lo, hi = sorted((nominal * min(factors), nominal * max(factors)))
        log = lo > 0
    # clipped to the parameter's valid range (the sweep doesn't run values outside it)
    b = checks.parameter_bounds(component).get(param.variable_name)
    if b is not None:
        lo, hi = max(lo, b[0]), min(hi, b[1])
        if lo > hi:
            return None
        log = log and lo > 0
    return lo, hi, log


def validated_spread(component):
    """{variable: [min, max]} over the passing validation tests (needs their results)."""
    spans = {}

    def add(var, lo, hi):
        spans[var] = [min(spans[var][0], lo), max(spans[var][1], hi)] if var in spans else [lo, hi]

    for inst in component.parameterisations():
        for test, kind in (('validation_test_baseline', 'baseline'), ('validation_test_calibrate', 'calibrate')):
            r = checks.load(component, test, inst)
            if r is None or r.status != checks.PASSED:
                continue
            spec = inst.validation.get(kind) or {}
            for var, (lo, hi) in (spec.get('parameter_ranges') or {}).items():
                add(var, float(lo), float(hi))
            for var, val in (r.metrics.get('validated_values') or {}).items():
                for x in (val if isinstance(val, list) else [val]):
                    add(var, float(x), float(x))
    return spans


def _module_index():
    # a system model's records may name versions of the extra libraries too
    return version_index(include_libraries=True)


def check(module_array_path, parameters_path, out=sys.stdout):
    """Returns the number of values outside the tested range."""
    from physiome_modules_testing import risk
    from physiome_modules_testing import module_array
    vessels = [{'name': r['name'], 'vessel_type': r.get('module_type'), 'BC_type': r.get('module_subtype')}
               for r in module_array.read_records(module_array_path)]
    from libcuflynx.utilities import parameters_file as pf
    from libcuflynx.utilities.parameter_names import model_name
    # the model's parameters file (nested JSON), by the names the model gives them
    values = {model_name(r['variable_name']): r['value'] for r in pf.read_parameter_rows(parameters_path)}
    index = _module_index()
    rows, outside, unknown, risks = [], 0, set(), []
    for vessel in vessels:
        component = index.get((vessel['vessel_type'], vessel['BC_type']))
        if component is None:
            unknown.add((vessel['vessel_type'], vessel['BC_type']))
            continue
        spread = validated_spread(component)
        mine = {}
        for p in component.parameters():
            name = p.variable_name if p.is_global else f"{p.variable_name}_{vessel['name']}"
            try:
                val = float(values[name])
            except (KeyError, ValueError):
                continue
            mine[p.variable_name] = val
            tr = tested_range(component, p)
            va = spread.get(p.variable_name)
            in_t = None if tr is None else tr[0] <= val <= tr[1]
            in_v = None if va is None else va[0] <= val <= va[1]
            outside += in_t is False
            rows.append((name, val, component.key, tr, in_t, va, in_v))
        lr = risk.local_risk(component, mine)
        if lr is not None:
            risks.append((vessel['name'], component.key, lr))

    def span(r):
        return '—' if r is None else f'[{r[0]:.4g}, {r[1]:.4g}]'

    def mark(ok):
        return 'no range' if ok is None else ('inside' if ok else 'OUTSIDE')

    print(f'{"parameter":32s} {"value":>12s}  {"module":24s} {"tested range":24s} {"":9s} {"validated":24s}', file=out)
    for name, val, mod, tr, in_t, va, in_v in sorted(rows, key=lambda r: (r[4] is not False, r[0])):
        print(f'{name:32s} {val:12.4g}  {mod:24s} {span(tr):24s} {mark(in_t):9s} {span(va):24s} {mark(in_v)}', file=out)
    if risks:
        print('\nestimated failure risk at these values (fitted classifier; nearest stored samples):', file=out)
        for vname, mod, lr in sorted(risks, key=lambda r: -r[2]['risk']):
            note = ' (outside the sampled box: extrapolated)' if lr['outside_box'] else ''
            model = (f"model {lr['model']:.2f}" + (f" (CV AUC {lr['cv_auc']:.2f})" if lr.get('cv_auc') else '')
                     if 'model' in lr else 'no model')
            print(f"  {vname:24s} {mod:24s} {model};  {lr['k']} nearest samples: {lr['risk']:.2f} "
                  f"[{lr['ci'][0]:.2f}, {lr['ci'][1]:.2f}]{note}", file=out)
    else:
        print('\nno failure-risk samples found: run `make risk MODULE=<module_type>` for the versions used', file=out)
    if unknown:
        print(f'\nnot in this library: {sorted(unknown)}', file=out)
    print(f'\n{outside} value(s) outside a tested range; {len(rows)} checked', file=out)
    return outside


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='cmd', required=True)
    ch = sub.add_parser('check', help="check a system model's parameters against module ranges")
    ch.add_argument('--module-array', required=True, help='the module array')
    ch.add_argument('--parameters', required=True)
    args = parser.parse_args(argv)
    return 1 if check(args.module_array, args.parameters) else 0


if __name__ == '__main__':
    sys.exit(main())
