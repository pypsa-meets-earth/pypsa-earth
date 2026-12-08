"""Read back and verify four-horizon cases, including exact controlled comparisons."""
import numpy as np
import pandas as pd
import pypsa

from nigeria_four_horizon import (
    ROOT, DATA, OUT, PILOT, PREP, HIST, HIST_ORIGINAL, STUDY, GAS,
    DEMAND, fleet, historical_series, save, sha, json,
)
from nigeria_results import canonical, extract_metrics
from verify_nigeria_2030_inputs import frame_equal
from types import SimpleNamespace

TOL = .001


def fixed_checks(n, prepared, metrics, path, manifest=None):
    spec = manifest.get('case_spec') if manifest else None
    c = pd.read_csv(path/'costs_processed.csv',index_col=0)
    years = prepared.snapshot_weightings.objective.sum()/8760
    for tech in ['solar','onwind','CCGT','OCGT','gas_steam','hydro',
                 'battery storage','battery inverter','HVAC overhead']:
        row = c.loc[tech]
        r = row['discount rate']
        crf = 1/row.lifetime if r == 0 else r/-np.expm1(-row.lifetime*np.log1p(r))
        assert np.isclose(row.capital_cost,(crf+row.FOM/100)*row.investment*years,rtol=1e-12)
    for tech in prepared.generators.carrier.unique():
        np.testing.assert_allclose(prepared.generators.loc[prepared.generators.carrier.eq(tech),'capital_cost'],
                                   c.at[tech,'capital_cost'],rtol=0,atol=1e-8)
    np.testing.assert_allclose(prepared.lines.capital_cost,
                               prepared.lines.length*c.at['HVAC overhead','capital_cost'],rtol=0,atol=1e-8)
    ids = prepared.storage_units.carrier.eq('battery')
    batteries = prepared.storage_units.loc[ids]
    np.testing.assert_allclose(batteries.capital_cost,
        c.at['battery inverter','capital_cost']+batteries.max_hours*c.at['battery storage','capital_cost'],atol=1e-8,rtol=0)
    assert batteries.max_hours.eq(prepared.meta['electricity']['max_hours']['battery']).all() and batteries.cyclic_state_of_charge.all()
    for comp, power in [('Generator','p_nom'),('StorageUnit','p_nom'),('Line','s_nom')]:
        table = n.df(comp)
        cap = table[power+'_opt']
        lo = table[power+'_min'].where(table[power+'_extendable'],table[power])
        hi = table[power+'_max'].where(table[power+'_extendable'],table[power])
        assert (cap >= lo-TOL).all() and (cap <= hi+TOL).all(),comp
    ceiling = n.get_switchable_as_dense('Generator','p_max_pu').mul(n.generators.p_nom_opt,axis=1)
    bound = float((n.generators_t.p-ceiling).max().max())
    assert bound <= TOL
    storage_ids = n.storage_units.index
    charge = n.storage_units_t.p_store.reindex(columns=storage_ids,fill_value=0)
    discharge = n.storage_units_t.p_dispatch.reindex(columns=storage_ids,fill_value=0)
    assert (discharge <= n.get_switchable_as_dense('StorageUnit','p_max_pu').mul(n.storage_units.p_nom_opt,axis=1)+TOL).all().all(), 'storage discharge bound'
    assert (charge <= -n.get_switchable_as_dense('StorageUnit','p_min_pu').mul(n.storage_units.p_nom_opt,axis=1)+TOL).all().all(), 'storage charge bound'
    assert (n.storage_units_t.state_of_charge <= (n.storage_units.p_nom_opt*n.storage_units.max_hours)+TOL).all().all()
    steam = prepared.generators.loc[prepared.generators.carrier.eq('gas_steam')]
    assert not steam.p_nom_extendable.any()
    gas = prepared.generators.loc[prepared.generators.carrier.isin(GAS)]
    np.testing.assert_allclose(gas.marginal_cost,gas.carrier.map(c.VOM)+c.at['gas','fuel']/gas.efficiency,rtol=0,atol=1e-8)
    assert prepared.carriers.loc[GAS,'co2_emissions'].eq(c.at['gas','co2_emissions']).all()
    expected_stock = (fleet(ROOT/spec['inputs']['fleet']) if spec else fleet()).query('revised_technology in @GAS').set_index('Name')
    stock = gas.loc[~gas.p_nom_extendable].copy()
    stock.index = stock.index.str.removeprefix('existing ')
    stock = stock.reindex(expected_stock.index)
    np.testing.assert_allclose(stock.p_nom,expected_stock.revised_mw,rtol=0,atol=1e-8)
    np.testing.assert_allclose(stock.p_max_pu,expected_stock.revised_availability,rtol=0,atol=1e-8)
    np.testing.assert_allclose(stock.efficiency,expected_stock.efficiency_hhv,rtol=0,atol=1e-8)
    historical = spec['historical'] if spec else metrics['model_year'] not in DEMAND
    if not historical:
        assert metrics['unserved_twh'] == 0 and len(n.buses)==9 and len(n.snapshots)==8784
        target = spec['horizon']['demand_twh'] if spec else DEMAND[metrics['model_year']]
        assert abs(metrics['demand_twh']-target) < 1e-8
        assert abs(n.snapshot_weightings.generators.sum()-8760) < 1e-8
        assert path.joinpath('physical_checks.json').is_file()
        assert json.loads(path.joinpath('physical_checks.json').read_text())['numerical_pass']
    else:
        assert len(n.snapshots) == n.snapshot_weightings.generators.sum() == 8784
        assert not n.generators.p_nom_extendable.any() and not n.storage_units.p_nom_extendable.any()
        assert not n.lines.s_nom_extendable.any()
        observed = historical_series(ROOT/spec['inputs']['historical_observations']) if spec else historical_series()
        np.testing.assert_allclose(n.loads_t.p_set.sum(axis=1),observed.tcn_delivered_proxy_mw,atol=1e-8,rtol=0)
        injections = n.generators_t.p.mul(n.generators.sign,axis=1).T.groupby(n.generators.bus).sum().T
        hydro = n.storage_units_t.p.T.groupby(n.storage_units.bus).sum().T
        loads = n.loads_t.p_set.T.groupby(n.loads.bus).sum().T
        residual = injections.add(hydro,fill_value=0).sub(loads,fill_value=0)
        for side in ('0','1'):
            flow = n.lines_t['p'+side].T.groupby(n.lines['bus'+side]).sum().T
            residual = residual.sub(flow,fill_value=0)
        peak_residual = float(residual.abs().max().max())
        assert peak_residual <= TOL, peak_residual
        save(path/'physical_checks.json',{'nodal_balance_max_mw':peak_residual,
            'generator_upper_bound_excess_mw':bound,'weighted_hours':8784,
            'unserved_twh':metrics['unserved_twh'],'numerical_pass':True})
    return bound


def solved_inputs(prepared, solved):
    import solve_network as solver

    cfg = prepared.meta
    solver.snakemake = SimpleNamespace(config=cfg)
    expected = solver.prepare_network(prepared.copy(),cfg['solving']['options'],cfg['solving']['options'])
    expected.calculate_dependent_values()
    expected.determine_network_topology(skip_isolated_buses=True)
    pd.testing.assert_index_equal(expected.snapshots,solved.snapshots)
    pd.testing.assert_frame_equal(expected.snapshot_weightings,solved.snapshot_weightings,check_exact=True)
    for component in expected.all_components - {'SubNetwork'}:
        attrs = expected.component_attrs[component]
        inputs = attrs.index[attrs.status.str.startswith('Input')]
        names = inputs.intersection(expected.df(component).columns)
        frame_equal(expected.df(component)[names],solved.df(component)[names],f'solved {component} inputs')
        for attr in inputs.intersection(list(expected.pnl(component))):
            pd.testing.assert_frame_equal(expected.pnl(component)[attr],solved.pnl(component)[attr],check_exact=True)


def controlled(a,b,cap=None):
    """Compare every input cell, allowing only independently reconstructed coefficients and a shared cap."""
    expected = a.copy()
    cfg = expected.meta
    other = b.meta
    changed_groups = []
    for group in ['renewable','battery']:
        ac = cfg['costs']['discountrate_groups'][group]
        bc = other['costs']['discountrate_groups'][group]
        if ac['rate'] != bc['rate']:
            changed_groups.append(group)
            ac['rate'] = bc['rate']
    if 'renewable' in changed_groups:
        selected = expected.generators.carrier.isin(['solar','onwind'])
        expected.generators.loc[selected,'capital_cost'] = b.generators.loc[selected,'capital_cost']
    if 'battery' in changed_groups:
        selected = expected.storage_units.carrier.eq('battery')
        expected.storage_units.loc[selected,'capital_cost'] = b.storage_units.loc[selected,'capital_cost']
    if cap is not None:
        expected.add('GlobalConstraint','CO2Limit',type='primary_energy',carrier_attribute='co2_emissions',sense='<=',constant=cap)
        cfg['co2']['limit'] = cap
        cfg['horizon_study']['cap_reference_solved_sha256'] = other['horizon_study']['cap_reference_solved_sha256']
    for fields, left, right in [
        (['name'],cfg['run'],other['run']),
        (['input_file'],cfg['costs'],other['costs']),
        (['scenario','nominal_renewable_wacc','nominal_battery_wacc','co2_cap_basis'],cfg['nigeria_study'],other['nigeria_study']),
        (['nominal_wacc'],cfg['horizon_study'],other['horizon_study'])]:
        for field in fields:
            left[field] = right[field]
    # Confirm that solver differences, when needed, are confined to tighter tolerances.
    for opts in [cfg['solving'],other['solving']]:
        options = opts['solver_options'][opts['solver']['options']]
        assert options['BarConvTol'] in {1e-6,1e-9}
        assert options.get('FeasibilityTol') in {None,1e-8}
        assert options.get('OptimalityTol') in {None,1e-8}
    cfg['solving'] = other['solving']
    assert canonical(cfg)==canonical(other),'unexpected configuration difference'
    for comp in expected.all_components:
        frame_equal(expected.df(comp),b.df(comp),comp)
        assert set(expected.pnl(comp)) == set(b.pnl(comp))
        for attr in expected.pnl(comp):
            pd.testing.assert_frame_equal(expected.pnl(comp)[attr],b.pnl(comp)[attr],check_exact=True)
    pd.testing.assert_index_equal(expected.snapshots,b.snapshots)
    pd.testing.assert_frame_equal(expected.snapshot_weightings,b.snapshot_weightings,check_exact=True)
    pd.testing.assert_frame_equal(expected.investment_period_weightings,b.investment_period_weightings,check_exact=True)


def audit():
    solved = {}
    report = []
    failures = []
    for file in sorted(OUT.glob('*/manifest.json')):
        path = file.parent
        manifest = json.loads(file.read_text())
        if not (path/'metrics.json').is_file():
            continue
        metrics = json.loads((path/'metrics.json').read_text())
        case = manifest['run_id']
        try:
            for entry in manifest['files'].values():
                assert sha(ROOT/entry['path']) == entry['sha256']
            assert sha(ROOT/manifest['result_path']) == manifest['solved_sha256'] == metrics['solved_sha256']
            a = pypsa.Network(ROOT/manifest['files']['prepared']['path'])
            n = pypsa.Network(ROOT/manifest['result_path'])
            solved_meta = n.meta.copy()
            assert solved_meta.pop('solver_result') == {'status':'ok','termination_condition':'optimal'}
            assert canonical(solved_meta)==canonical(a.meta)
            solved_inputs(a,n)
            fresh = extract_metrics(n)
            for key in ['objective_usd','planning_supply_cost_usd','replacement_system_cost_usd',
                        'emissions_mt','demand_twh','served_twh','unserved_twh','renewable_share']:
                assert np.isclose(fresh[key],metrics[key],rtol=1e-10,atol=1e-8),key
            bound = fixed_checks(n,a,metrics,path)
            if manifest['capped']:
                assert metrics['emissions_mt'] <= manifest['cap_tco2']/1e6+1e-5
            basis = manifest['technology_cost_case']
            solved[(metrics['model_year'],metrics['scenario'],metrics['capped'],basis)] = (a,metrics)
            report.append({'run_id':case,'checks_pass':True,'generator_bound_excess_mw':bound})
        except (AssertionError, ValueError, KeyError) as exc:
            failures.append({'run_id':case,'error':str(exc)})
    pairs=[]
    for (year,scenario,capped,basis),(n,m) in solved.items():
        if not capped and scenario in {'capex','blended_capex'}:
            match = 'commercial' if scenario == 'capex' else 'blended'
            try:
                ref,rm = solved[year,match,False,basis]
                assert m['objective_usd'] <= rm['objective_usd']+max(1,rm['objective_usd']*1e-5), 'lower CAPEX objective'
                hit = ref.generators.carrier.eq('CCGT')
                expected = ref.copy()
                expected.generators.loc[hit,'capital_cost'] = n.generators.loc[hit,'capital_cost']
                for comp in expected.all_components:
                    frame_equal(expected.df(comp),n.df(comp),comp)
                    for attr in expected.pnl(comp):
                        pd.testing.assert_frame_equal(expected.pnl(comp)[attr],n.pnl(comp)[attr],check_exact=True)
                ref_cost = pd.read_csv(OUT/rm['run_id']/'costs_processed.csv',index_col=0).loc['CCGT']
                low_cost = pd.read_csv(OUT/m['run_id']/'costs_processed.csv',index_col=0).loc['CCGT']
                assert np.isclose(low_cost.investment/ref_cost.investment,1450/2100,rtol=1e-12)
                assert np.isclose(low_cost.investment*low_cost.FOM,ref_cost.investment*ref_cost.FOM,rtol=1e-12)
                pairs.append({'run_id':m['run_id'],'matched_reference':rm['run_id'],'scope_pass':True})
            except (AssertionError,ValueError,KeyError) as exc:
                failures.append({'run_id':m['run_id'],'error':str(exc)})
        if year == 2024 or scenario not in ['commercial','reform','blended','adverse']:
            continue
        if not capped and scenario == 'commercial':
            continue
        try:
            base,bm = solved[year,'commercial',False,basis]
            cap = .7*bm['emissions_mt']*1e6 if capped else None
            controlled(base,n,cap)
            if capped:
                uncapped = solved[year,scenario,False,basis][1]
                assert m['objective_usd'] >= uncapped['objective_usd']-max(1,uncapped['objective_usd']*1e-5)
                assert m['emissions_mt'] <= cap/1e6+1e-5
                dual = m['cap_shadow_usd_tco2']
                assert np.isfinite(dual) and dual >= -1e-5
                slack_tco2 = max(0.,cap-1e6*m['emissions_mt'])
                assert slack_tco2*max(0.,dual) <= max(1.,m['objective_usd']*1e-6), 'cap complementary slackness'
                if uncapped['emissions_mt'] < cap/1e6-1e-5:
                    assert dual <= 1e-3, 'dual of nonbinding cap'
            if not capped and scenario in ['reform','blended']:
                assert m['objective_usd'] <= bm['objective_usd']+max(1,bm['objective_usd']*1e-5)
            pairs.append({'run_id':m['run_id'],'matched_reference':bm['run_id'],'scope_pass':True})
        except (AssertionError,ValueError,KeyError) as exc:
            failures.append({'run_id':m['run_id'],'error':str(exc)})
    protected = json.loads((PILOT/'protected_manifest.json').read_text())
    for m in PILOT.glob('*_inputs.json'):
        entry=json.loads(m.read_text())
        protected[str(ROOT/entry['prepared'])]=entry['prepared_sha256']
        protected[str(ROOT/entry['config'])]=entry['config_sha256']
        metric=json.loads(m.with_name(m.name.replace('_inputs','_metrics')).read_text())
        protected[str(ROOT/'results'/metric['run_id']/'networks'/PREP.name)]=metric['network_sha256']
    protected.update(json.loads((OUT/'additional_protected_inputs.json').read_text()))
    changed=[k for k,v in protected.items() if not __import__('pathlib').Path(k).is_file() or sha(k)!=v]
    save(OUT/'verification.json',{'individual_passes':report,'matched_passes':pairs,'failures':failures,
                                  'protected_files':len(protected),'protected_changed':changed})
    print(f'{len(report)} individual and {len(pairs)} matched checks passed')
    if failures or changed:
        raise RuntimeError({'failed_checks':failures,'protected_changed':changed})


if __name__ == '__main__':
    audit()
