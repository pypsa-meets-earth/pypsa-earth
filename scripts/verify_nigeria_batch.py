"""Summarize authoritative reproduction and check frozen archive fingerprints."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

from nigeria_four_horizon import ROOT, OUT, PILOT, PREP, save, sha

AUDIT_INPUTS = [
    'Snakefile.nigeria','scripts/run_nigeria_model.py','scripts/nigeria_model_config.py',
    'scripts/nigeria_four_horizon.py','scripts/audit_nigeria_four_horizon.py',
    'scripts/verify_nigeria_2030_inputs.py','scripts/solve_network.py','scripts/process_cost_data.py',
    'scripts/compare_nigeria_reproduction.py','analysis/nigeria_four_horizon/analyze.py',
]


def read(path):
    return json.loads(path.read_text())


def verify(case_paths, output):
    fingerprint = lru_cache(None)(sha)
    archive = read(PILOT/'protected_manifest.json')
    archive.update(read(OUT/'additional_protected_inputs.json'))
    for record in PILOT.glob('*_inputs.json'):
        input_data = read(record)
        metrics = read(record.with_name(record.name.replace('_inputs','_metrics')))
        archive[str(ROOT/input_data['prepared'])] = input_data['prepared_sha256']
        archive[str(ROOT/input_data['config'])] = input_data['config_sha256']
        archive[str(ROOT/'results'/metrics['run_id']/'networks'/PREP.name)] = metrics['network_sha256']
    cases = []
    metrics_by_case = {}
    manifests_by_case = {}
    for folder in case_paths:
        manifest_file = folder/'manifest.json'
        manifest = read(manifest_file)
        proof = read(folder/'reproduction.json')
        physical = read(folder/'physical_checks.json')
        assert proof['passed'] and physical['numerical_pass']
        for entry in manifest['files'].values():
            assert fingerprint(ROOT/entry['path']) == entry['sha256'],entry['path']
        assert fingerprint(ROOT/manifest['result_path']) == manifest['solved_sha256']
        assert manifest['solved_sha256'] == proof['new_solved_sha256']
        metrics_by_case[folder.name] = read(folder/'metrics.json')
        manifests_by_case[folder.name] = manifest
        baseline = ROOT/'configs/nigeria_model/preliminary_cases.json'
        old = read(ROOT/read(baseline)[folder.name])
        for entry in old['files'].values():
            archive.setdefault(str(ROOT/entry['path']),entry['sha256'])
        archive.setdefault(str(ROOT/old['result_path']),old['solved_sha256'])
        cases.append({'case':folder.name,'reference':proof['preliminary_run_id'],
                      'prepared_inputs_match':proof['prepared_input_equivalence'],
                      'system_metrics_match':proof['passed'],
                      'all_metrics_match':proof['all_metrics_match'],
                      'metrics_outside_tolerance':proof['metrics_outside_tolerance'],
                      'small_system_differences':proof['small_system_differences'],
                      'solver_termination':manifest['solver_termination'],'solver_attempts':manifest['attempts'],
                      'manifest_sha256':fingerprint(manifest_file),
                      'solved_sha256':manifest['solved_sha256']})
    changed = [path for path,value in archive.items() if not Path(path).is_file() or fingerprint(Path(path))!=value]
    if changed:
        raise ValueError(f'Frozen archive fingerprints differ: {changed}')
    cap_checks = []
    for key,manifest in manifests_by_case.items():
        if not manifest['capped']:
            continue
        spec = manifest['case_spec']
        base = metrics_by_case[f"{spec['model_year']}_{spec['scenario']}"]
        cap = manifest['cap_tco2']
        if spec['cap_reference']:
            reference = metrics_by_case[spec['cap_reference']]
            assert abs(cap-reference['emissions_mt']*spec['budget']['fraction']*1e6) < 1e-8
        current = metrics_by_case[key]
        assert current['emissions_mt'] <= cap/1e6 + 1e-5
        assert current['objective_usd'] >= base['objective_usd']*(1-1e-5)
        cap_checks.append({'case':key,'cap_tco2':cap,'emissions_mt':current['emissions_mt'],
                           'premium_usd':current['planning_supply_cost_usd']-base['planning_supply_cost_usd']})
    save(output,{'completed_cases':len(cases),'reproduced_cases':sum(c['system_metrics_match'] for c in cases),
                 'all_metrics_match_count':sum(c['all_metrics_match'] for c in cases),
                 'matched_cap_checks':cap_checks,
                 'protected_files_verified':len(archive),'protected_files_changed':changed,
                 'workflow_sha256':{p:fingerprint(ROOT/p) for p in AUDIT_INPUTS},
                 'cases':cases})
    print(f'{len(cases)} cases reproduced and {len(archive)} archived inputs/outputs verified')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('proofs',type=Path,nargs='+')
    args = parser.parse_args()
    verify([path.parent for path in args.proofs],args.output)
