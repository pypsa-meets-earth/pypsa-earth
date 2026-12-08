"""Compare a fresh Snakemake solve with the frozen, verified preliminary case."""
import argparse
import copy
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pypsa

from nigeria_four_horizon import ROOT, save, sha
from nigeria_results import canonical
from verify_nigeria_2030_inputs import frame_equal

RELATIVE_TOLERANCE = 1e-5
ABSOLUTE_INPUT_TOLERANCE = 1e-8
CAPACITY_TOLERANCE = .001


def load(path):
    return json.loads(path.read_text())


def check_config(old, new, capped):
    """Permit output identity, cost location, evidence labels and numerical retries."""
    a, b = copy.deepcopy(old), copy.deepcopy(new)
    a['run']['name'] = b['run']['name']
    a['costs']['input_file'] = b['costs']['input_file']
    a['nigeria_study']['cost_source_sha256'] = b['nigeria_study']['cost_source_sha256']
    for label in ['demand_source','technology_cost_case']:
        a['horizon_study'][label] = b['horizon_study'][label]
    if capped:
        a['horizon_study']['cap_reference_solved_sha256'] = b['horizon_study']['cap_reference_solved_sha256']
        a['co2']['limit'] = b['co2']['limit']
    for cfg in (a,b):
        opts = cfg['solving']['solver_options'][cfg['solving']['solver']['options']]
        for field in ['BarConvTol','FeasibilityTol','OptimalityTol']:
            opts.pop(field,None)
    if canonical(a) != canonical(b):
        top = [key for key in set(a)|set(b) if canonical(a.get(key)) != canonical(b.get(key))]
        # The historical EUR-to-USD penalty conversion may round at machine precision.
        av = a['solving']['options']['load_shedding']
        bv = b['solving']['options']['load_shedding']
        if 'solving' in top and isinstance(av,float) and isinstance(bv,float):
            if np.isclose(av,bv,atol=1e-12,rtol=0):
                a['solving']['options']['load_shedding'] = bv
        if canonical(a) != canonical(b):
            raise AssertionError(f'Resolved configuration differs in {top}')


def check_prepared(old, new, old_manifest, new_manifest):
    pd.testing.assert_index_equal(old.snapshots,new.snapshots)
    pd.testing.assert_frame_equal(old.snapshot_weightings,new.snapshot_weightings,check_exact=True)
    pd.testing.assert_index_equal(old.investment_periods,new.investment_periods)
    pd.testing.assert_frame_equal(old.investment_period_weightings,new.investment_period_weightings,check_exact=True)
    assert old.all_components == new.all_components
    capped = old_manifest['capped']
    cap_diff = None
    for comp in old.all_components:
        table = old.df(comp).copy()
        if comp == 'GlobalConstraint' and capped:
            before = table.at['CO2Limit','constant']
            after = new.df(comp).at['CO2Limit','constant']
            assert np.isclose(before,after,rtol=RELATIVE_TOLERANCE,atol=10.)
            assert np.isclose(after,new_manifest['cap_tco2'],rtol=0,atol=ABSOLUTE_INPUT_TOLERANCE)
            cap_diff = after-before
            table.at['CO2Limit','constant'] = after
        frame_equal(table,new.df(comp),f'prepared {comp}')
        assert old.pnl(comp).keys() == new.pnl(comp).keys()
        for attr in old.pnl(comp):
            pd.testing.assert_frame_equal(old.pnl(comp)[attr],new.pnl(comp)[attr],check_exact=True,
                                          obj=f'prepared {comp}.{attr}')
    check_config(old.meta,new.meta,capped)
    for key in ['raw_costs','processed_costs']:
        a = pd.read_csv(ROOT/old_manifest['files'][key]['path'])
        b = pd.read_csv(ROOT/new_manifest['files'][key]['path'])
        frame_equal(a,b,key)
    return cap_diff


def metric_rows(old, new):
    rows = []
    metrics = {'objective_usd','planning_supply_cost_usd','replacement_system_cost_usd','operating_usd',
               'investment_annuity_usd','demand_twh','served_twh','unserved_twh','emissions_mt',
               'renewable_share','primary_generation_twh','gas_use_twh_hhv','battery_energy_gwh',
               'battery_charge_twh','battery_loss_twh','battery_discharge_twh','battery_power_gw',
               'cap_shadow_usd_tco2','line_expansion_gw_km','planning_cost_per_served_mwh'}
    metrics |= {k for k in old if k.startswith(('generation_','new_','retained_','capacity_'))}
    for k in sorted(metrics & old.keys() & new.keys()):
        old_value,new_value = old[k],new[k]
        if not isinstance(old_value,(float,int)) or not isinstance(new_value,(float,int)):
            continue
        if not np.isfinite(old_value) and not np.isfinite(new_value):
            continue
        tol = CAPACITY_TOLERANCE if k.endswith(('_gw','_gwh')) else max(1e-7,abs(old_value)*RELATIVE_TOLERANCE)
        if k == 'unserved_twh':
            tol = 1e-12 if abs(old_value) < 1e-12 else abs(old_value)*RELATIVE_TOLERANCE
        diff = new_value-old_value
        rows.append({'metric':k,'preliminary':old_value,'authoritative':new_value,
                     'difference':diff,'tolerance':tol,'within_tolerance':abs(diff)<=tol})
    return rows


def detailed_results(old, new):
    entries = []
    for component, power in [('Generator','p_nom_opt'),('StorageUnit','p_nom_opt'),('Line','s_nom_opt')]:
        a,b = old.df(component),new.df(component)
        pd.testing.assert_index_equal(a.index,b.index)
        for item in a.index:
            before,after = float(a.at[item,power]),float(b.at[item,power])
            entries.append({'component':component,'name':item,'metric':power,
                            'preliminary':before,'authoritative':after,'difference':after-before,
                            'within_1_mw_or_mva':abs(after-before)<=1.})
    # Dispatch is compared as annual weighted energy, so equivalent hourly
    # schedules on an LP's optimal face do not fail input equivalence.
    for component, attribute in [('Generator','p'),('StorageUnit','p_store'),
                                 ('StorageUnit','p_dispatch'),('Line','p0')]:
        a = old.pnl(component)[attribute].mul(old.snapshot_weightings.generators,axis=0).sum()
        b = new.pnl(component)[attribute].mul(new.snapshot_weightings.generators,axis=0).sum()
        names = a.index.union(b.index)
        for item in names:
            before,after = float(a.get(item,0.)),float(b.get(item,0.))
            entries.append({'component':component,'name':item,'metric':f'{attribute}_mwh',
                            'preliminary':before,'authoritative':after,'difference':after-before})
    return entries


def compare(folder,mapping):
    new = load(folder/'manifest.json')
    old_path = ROOT/mapping[folder.name]
    old = load(old_path)
    before = load(old_path.with_name('metrics.json'))
    after = load(folder/'metrics.json')
    assert (old['model_year'],old['scenario'],old['capped']) == (new['model_year'],new['scenario'],new['capped'])
    assert new['solver_termination'] == old['solver_termination'] == {'status':'ok','termination_condition':'optimal'}
    for manifest in [old,new]:
        for key in ['prepared','config','raw_costs','processed_costs']:
            entry = manifest['files'][key]
            assert sha(ROOT/entry['path']) == entry['sha256'],key
        assert sha(ROOT/manifest['result_path']) == manifest['solved_sha256']
    p_old,p_new = (pypsa.Network(ROOT/man['files']['prepared']['path']) for man in [old,new])
    cap_diff = check_prepared(p_old,p_new,old,new)
    rows = metric_rows(before,after)
    dispatch_detail = detailed_results(*(pypsa.Network(ROOT/man['result_path']) for man in [old,new]))
    mandatory = {'objective_usd','planning_supply_cost_usd','demand_twh','served_twh','unserved_twh'}
    failed = [r['metric'] for r in rows if not r['within_tolerance']]
    # An LP with interchangeable sites can reproduce the objective at another
    # near-optimal point. Retain every strict discrepancy. The separate
    # reporting envelope permits at most 1 kt and 0.01 percentage points for
    # interpreted findings, while the objective and physical gates stay strict.
    reporting_limits = {'emissions_mt':.001,'renewable_share':.0001}
    small_system_differences = [r['metric'] for r in rows if r['metric'] in reporting_limits
                                and not r['within_tolerance']
                                and abs(r['difference']) <= reporting_limits[r['metric']]]
    system_keys = mandatory | {'emissions_mt','renewable_share','primary_generation_twh'}
    system_match = not (system_keys.intersection(failed) - set(small_system_differences))
    proof = {'case':folder.name,'preliminary_run_id':old['run_id'],
             'prepared_input_equivalence':True,'cap_difference_tco2':cap_diff,
             'passed':system_match,'all_metrics_match':not failed,'metrics_outside_tolerance':failed,
             'reporting_limits':reporting_limits,'small_system_differences':small_system_differences,
             'solver_options_differ':new['attempts'][-1]['solver_options'] !=
                 p_old.meta['solving']['solver_options'][p_old.meta['solving']['solver']['options']],
             'preliminary_solved_sha256':old['solved_sha256'],'new_solved_sha256':new['solved_sha256'],
             'solver_termination':new['solver_termination'],'comparison':rows,
             'asset_comparison':dispatch_detail}
    save(folder/'reproduction.json',proof)
    print(json.dumps({k:v for k,v in proof.items() if k not in {'comparison','asset_comparison'}},indent=2))
    if not system_match:
        raise ValueError(f'Material reproduction differences: {failed}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--mapping',type=Path,required=True)
    args = parser.parse_args()
    compare(args.directory,load(args.mapping))
