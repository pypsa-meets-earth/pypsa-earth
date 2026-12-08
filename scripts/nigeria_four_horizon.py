"""Independent Nigerian electricity dispatch and expansion cases using frozen physical caches."""
import argparse
import logging
import os
import shutil
from pathlib import Path
from contextlib import chdir

from nigeria_2030_revision import (
    ROOT, PREP, SimpleNamespace, copy, costs, json, np, pd, pypsa, save, sha, yaml,
)
from nigeria_consistency import real_rate
from nigeria_results import extract_metrics, canonical
from audit_nigeria_2030_revision import audit_network
from verify_nigeria_2030_inputs import frame_equal
from nigeria_model_config import STUDY_CONFIG

STUDY = 'nigeria_four_horizon'
DATA = ROOT/'data'/STUDY
OUT = ROOT/'analysis'/STUDY
CONFIG = ROOT/'configs'/STUDY
PILOT = ROOT/'analysis/nigeria_2030_revision_20261207'
HIST = ROOT/'networks/nigeria_2024_validation/elec_s_10_ec_lv1.0_1h.nc'
HIST_ORIGINAL = ROOT/'results/nigeria_2024_validation/networks'/HIST.name
DEMAND = {2030: 78., 2035: 160., 2040: 209., 2045: 301.}
PEAK = {2030: 12., 2040: 31., 2045: 45.}
GAS = ['gas_steam', 'CCGT', 'OCGT']
NERC = 'https://nerc.gov.ng/wp-content/uploads/2025/07/2024-Annual-Report-1.pdf'
STEAM = 'https://www.nijotech.com/index.php/nijotech/article/download/754/631/1447'
ATB = 'https://oedi-data-lake.s3.amazonaws.com/ATB/electricity/csv/2025/v2.0.0/ATBe.csv'
NIRP = 'NIRP 2024 (published 2025), Table 6, Summary of results, NIRP scenario'
RATES = {'commercial': .1379, 'reform': .11, 'blended': .07, 'adverse': .20,
         'P2': .1179, 'P3': .0979, 'P4': .0779, 'P_match': .0979}
SWEEP = [.07, .09, .11, .12, .13, .1379, .1468, .16, .17, .18, .20]
CASE_NAMES = ['commercial', 'reform', 'blended', 'adverse', 'uniform10', 'P1', 'P2',
              'P3', 'P4', 'P_match', 'capex', 'gas100', 'battery1468', 'constant_capex',
              'blended_capex'] + [f'w{round(rate*10000):04d}' for rate in SWEEP]


def fleet(path=DATA/'reference_fleet.csv'):
    plants = pd.read_csv(path,float_precision='round_trip')
    if not plants.Name.is_unique:
        raise ValueError('Duplicated plant names in reference fleet')
    fixed_gas = plants.revised_technology.isin(GAS)
    gas = plants.loc[fixed_gas]
    if (not gas.revised_mw.gt(0).all() or not gas.efficiency_hhv.between(0,1,inclusive='right').all()
            or not gas.revised_available_mw.between(0,gas.revised_mw).all()):
        raise ValueError('Invalid installed MW, available MW or HHV efficiency in reference fleet')
    plants['revised_availability'] = plants.revised_available_mw / plants.revised_mw
    return plants


def historical_series(path=DATA/'historical_tcn_2024.csv'):
    data = pd.read_csv(path, index_col='snapshot',parse_dates=True,float_precision='round_trip')
    if not data.index.is_unique or not data.tcn_delivered_proxy_mw.ge(0).all():
        raise ValueError('Invalid historical timestamps or delivered load')
    return data


def case_key(year, scenario, capped=False, tighter=False):
    key = f'{STUDY}_{year}_{scenario}'
    if year > 2030 and scenario != 'constant_capex':
        key += '_components'
    return key + ('_cap30' if capped else '') + ('_tight' if tighter else '')


def cost_inputs(cfg, case):
    settings = case['settings']
    raw = pd.read_csv(ROOT/case['inputs']['raw_cost_anchor'])
    raw['year'] = case['model_year']
    ratios = dict(settings.get('capital_cost_multipliers',{}))
    if case['projected']:
        projections = pd.read_csv(ROOT/case['inputs']['projections'])
        projections = projections.loc[projections.year.eq(case['model_year'])]
        required = {'solar','onwind','battery inverter','battery storage'}
        if not projections.technology.is_unique or set(projections.technology) != required:
            raise ValueError(f"Missing or duplicated CAPEX projections for {case['model_year']}")
        for row in projections.itertuples():
            ratios[row.technology] = row.ratio*ratios.get(row.technology,1.)
    for technology, ratio in ratios.items():
        if not np.isfinite(ratio) or ratio <= 0:
            raise ValueError(f'Invalid CAPEX multiplier for {technology}: {ratio}')
        techs = [technology,'solar-utility'] if technology == 'solar' else [technology]
        investment = raw.technology.isin(techs)&raw.parameter.eq('investment')
        fom = raw.technology.isin(techs)&raw.parameter.eq('FOM')
        if not investment.any() or not fom.any():
            raise ValueError(f'Missing investment or FOM for {technology}')
        raw.loc[investment,'value'] *= ratio
        raw.loc[fom,'value'] /= ratio
    steam = raw[raw.technology.eq('OCGT')].copy()
    steam['technology'] = 'gas_steam'
    steam['source'] = 'OCGT cost proxy for gas-steam replacement-equivalent reporting and VOM only'
    steam.loc[steam.parameter.eq('efficiency'),'value'] = settings['steam_cost_proxy_efficiency']
    raw = pd.concat([raw,steam],ignore_index=True)
    fuel_spec = settings['fuel']
    fuel = fuel_spec['real_2024_usd_mwh_at_reference_quote']*(
        fuel_spec['quote_usd_mmbtu']/fuel_spec['reference_quote_usd_mmbtu'])
    cfg['costs']['fuel'].update(gas=fuel,gas_steam=fuel)
    cfg['costs']['efficiency'].update(settings['new_gas_efficiency'],
                                     gas_steam=settings['steam_cost_proxy_efficiency'])
    cfg['costs']['included_technologies'].append('gas_steam')
    return raw


def configure(base, case, run):
    year, scenario, historical = (case[key] for key in ['model_year','scenario','historical'])
    settings = case['settings']
    cfg = copy.deepcopy(base.meta)
    cfg.pop('solver_result',None)
    original = pypsa.Network(ROOT/case['inputs']['expansion_template']).meta if historical else base.meta
    if historical:
        cfg['costs'] = copy.deepcopy(original['costs'])
        cfg['nigeria_study'] = copy.deepcopy(original['nigeria_study'])
    cfg['run']['name'] = run
    cfg['costs']['year'] = year
    nominal_by_tech = settings['nominal_wacc']
    nominal = {'renewable':nominal_by_tech['solar'],'battery':nominal_by_tech['battery'],
               'fossil':nominal_by_tech['gas'],'hydro':nominal_by_tech['hydro'],
               'transmission':nominal_by_tech['transmission']}
    groups = cfg['costs']['discountrate_groups']
    groups['fossil']['carriers'].append('gas_steam')
    for group,rate in nominal.items():
        groups[group]['rate'] = real_rate(rate,settings['inflation'])
    if nominal_by_tech['onwind'] != nominal_by_tech['solar']:
        groups['renewable']['carriers'].remove('onwind')
        groups['onwind'] = {'rate':real_rate(nominal_by_tech['onwind'],settings['inflation']),
                            'carriers':['onwind']}
        nominal['onwind'] = nominal_by_tech['onwind']
    audit = cfg['nigeria_study']
    audit.pop('existing_gas_derating',None)
    audit.update(scenario=scenario,group='historical_dispatch' if historical else 'four_horizon',
                 inflation_assumption=settings['inflation'],
                 nominal_renewable_wacc=nominal['renewable'],nominal_battery_wacc=nominal['battery'],
                 nominal_gas_wacc=nominal['fossil'],model_year=year,
                 new_gas_availability=settings['new_gas_availability'],
                 gas_usd_per_mmbtu=settings['fuel']['quote_usd_mmbtu'],
                 gas_quote_price_year=settings['fuel']['quote_year'],
                 co2_cap_basis='70% of same-year commercial emissions' if case['budget']=={'fraction':.70,'reference':'commercial'}
                     else 'configured analytical cap' if case['budget'] else 'uncapped')
    cfg['solving'] = copy.deepcopy(original['solving'])
    opts = cfg['solving']['solver']['options']
    cfg['solving']['solver_options'][opts] = copy.deepcopy(settings['solver_options'])
    cfg['solving']['options']['load_shedding'] = settings['historical_shedding_usd_per_mwh']/1000 if historical else False
    cfg['electricity']['max_hours']['battery'] = settings['battery_hours']
    if historical:
        audit['boundary'] = 'Historical ten buses, TCN delivered load proxy, static lines'
    else:
        audit['annual_demand_twh'] = float(case['horizon']['demand_twh'])
    cfg['horizon_study'] = {'model_year':year,'weather_year':cfg['load_options']['weather_year'],
                            'nominal_wacc':nominal,'fleet_version':'NERC2024_TCN_fixed_fleet_v1',
                            'demand_source':case['horizon']['demand_source'],
                            'technology_cost_case':'ATB 2025 Moderate separate power and energy ratios'
                                                   if case['projected'] else 'Nigeria 2030 constant CAPEX'}
    assert 0 < settings['battery_hours'] and 0 <= settings['new_gas_availability'] <= 1
    assert all(0 < value <= 1 for value in settings['new_gas_efficiency'].values())
    return cfg


def prepare(case, folder, reference_metrics=None):
    from process_cost_data import load_costs

    year, scenario, historical = (case[key] for key in ['model_year','scenario','historical'])
    run = folder.name
    capped = case['budget'] is not None
    folder.mkdir(parents=True,exist_ok=True)
    cfg_file = folder/'resolved.yaml'
    input_path = folder/'prepared.nc'
    result_path = folder/'solved.nc'
    physical = ROOT/case['inputs']['physical']
    n = pypsa.Network(physical)
    base = n.copy()
    cfg = configure(base,case,run)
    plant = fleet(ROOT/case['inputs']['fleet'])
    raw = cost_inputs(cfg,case)
    raw_path = folder/'costs_raw.csv'
    raw.to_csv(raw_path,index=False)
    cfg['costs']['input_file'] = str(raw_path.relative_to(ROOT))
    cfg['nigeria_study']['cost_source_sha256'] = sha(raw_path)
    cfg['nigeria_study']['gas_real_2024_usd_per_mwh'] = cfg['costs']['fuel']['gas']
    if historical:
        n.snapshot_weightings.loc[:,:] = 1.
    years = n.snapshot_weightings.objective.sum()/cfg['costs']['reference_year_hours']
    if np.isclose(years,1,atol=1e-14,rtol=0):
        years = 1.
    c = load_costs(raw_path,cfg['costs'],cfg['electricity']['max_hours'],years)
    c.to_csv(folder/'costs_processed.csv')
    source_map = 'nigeria_2024_validation' if historical else 'nigeria_final_v1_B2'
    inherited = n.generators.carrier.isin(GAS)&~n.generators.p_nom_extendable
    invalid_bus = ~plant.loc[plant.revised_technology.isin(GAS),source_map].isin(n.buses.index)
    if invalid_bus.any():
        raise ValueError('Reference gas fleet contains a bus absent from the selected cache')
    n.mremove('Generator', n.generators.index[inherited])
    n.add('Carrier','gas_steam',nice_name='Gas steam',color='#8c564b',co2_emissions=c.at['gas','co2_emissions'])
    n.carriers.loc[GAS,'co2_emissions'] = c.at['gas','co2_emissions']
    for row in plant[plant.revised_technology.isin(GAS)].to_dict('records'):
        tech, mw, eta = row['revised_technology'], row['revised_mw'], row['efficiency_hhv']
        n.add('Generator', f"existing {row['Name']}", bus=row[source_map], carrier=tech,
              p_nom=mw, p_nom_min=mw, p_nom_max=mw, p_max_pu=row['revised_availability'],
              efficiency=eta, capital_cost=c.at[tech,'capital_cost'],
              marginal_cost=c.at[tech,'VOM']+c.at['gas','fuel']/eta)
    for tech in ['CCGT','OCGT','solar','onwind']:
        selected = n.generators.carrier.eq(tech) & ~n.generators.index.str.startswith('existing ')
        n.generators.loc[selected,'capital_cost'] = c.at[tech,'capital_cost']
        if tech in GAS:
            n.generators.loc[selected,'p_max_pu'] = cfg['nigeria_study']['new_gas_availability']
            n.generators.loc[selected,'marginal_cost'] = c.at[tech,'marginal_cost']
            n.generators.loc[selected,'efficiency'] = c.at[tech,'efficiency']
            for attribute in ['p_max_pu','efficiency','marginal_cost']:
                panel = n.pnl('Generator')[attribute]
                for name in panel.columns.intersection(n.generators.index[selected]):
                    panel[name] = n.generators.at[name,attribute]
    battery = n.storage_units.carrier.eq('battery')
    n.storage_units.loc[battery,'max_hours'] = cfg['electricity']['max_hours']['battery']
    n.storage_units.loc[battery,'capital_cost'] = c.at['battery','capital_cost']
    n.lines['capital_cost'] = c.at['HVAC overhead','capital_cost']*n.lines.length
    load = base.get_switchable_as_dense('Load','p_set')
    if historical:
        series = historical_series(ROOT/case['inputs']['historical_observations']).reindex(n.snapshots)
        assert series.tcn_delivered_proxy_mw.notna().all()
        share = load.div(load.sum(axis=1).replace(0,np.nan),axis=0)
        share = share.fillna(load.sum()/load.sum().sum())
        n.loads_t.p_set = share.mul(series.tcn_delivered_proxy_mw,axis=0)
        for component, p in [('Generator','p_nom'),('StorageUnit','p_nom'),('Line','s_nom')]:
            assert not n.df(component)[p+'_extendable'].any()
        cfg['nigeria_study']['annual_demand_twh'] = float(series.tcn_delivered_proxy_mw.sum()/1e6)
    else:
        n.loads_t.p_set = load*(cfg['nigeria_study']['annual_demand_twh']*1e6/load.mul(base.snapshot_weightings.generators,axis=0).sum().sum())
    if capped:
        budget = case['budget']
        if reference_metrics:
            reference = json.loads(reference_metrics.read_text())
            assert reference['solver_status'] == 'optimal'
            assert reference['model_year'] == year and not reference['capped']
            cap = reference['emissions_mt']*budget['fraction']*1e6
            cfg['horizon_study']['cap_reference_solved_sha256'] = reference['solved_sha256']
        else:
            cap = float(budget['absolute_tco2'])
        cfg['co2']['limit'] = cap
        n.add('GlobalConstraint','CO2Limit',type='primary_energy',carrier_attribute='co2_emissions',sense='<=',constant=cap)
    n.meta = cfg
    cfg['nigeria_audit'] = {**cfg.get('nigeria_audit',{}),
                            'annual_demand_mwh': cfg['nigeria_study']['annual_demand_twh']*1e6,
                            'hydro_multiplier': cfg['renewable']['hydro'].get('multiplier',1.)}
    n.meta = cfg
    for attr in ['inflow','p_min_pu']:
        component = 'StorageUnit' if attr == 'inflow' else 'Generator'
        pd.testing.assert_frame_equal(base.pnl(component)[attr], n.pnl(component)[attr], check_exact=True)
    gas = n.generators[n.generators.carrier.isin(GAS)]
    assert gas[gas.carrier.eq('gas_steam')].p_nom_extendable.eq(False).all()
    assert gas[gas.p_nom_extendable].p_nom.eq(0).all()
    assert gas[gas.p_nom_extendable].index.equals(base.generators.index[base.generators.carrier.isin(GAS)&base.generators.p_nom_extendable])
    np.testing.assert_allclose(gas.marginal_cost, gas.carrier.map(c.VOM)+c.at['gas','fuel']/gas.efficiency)
    np.testing.assert_allclose(n.carriers.loc[GAS,'co2_emissions'], c.at['gas','co2_emissions'])
    cfg_file.parent.mkdir(parents=True, exist_ok=True)
    cfg_file.write_text(yaml.safe_dump(cfg, sort_keys=False))
    input_path.parent.mkdir(parents=True, exist_ok=True)
    n.export_to_netcdf(input_path)
    saved = pypsa.Network(input_path)
    for comp in sorted(n.all_components):
        frame_equal(n.df(comp), saved.df(comp), comp)
        for attr in n.pnl(comp):
            pd.testing.assert_frame_equal(n.pnl(comp)[attr], saved.pnl(comp)[attr], check_exact=True)
    pd.testing.assert_frame_equal(n.snapshot_weightings, saved.snapshot_weightings, check_exact=True)
    assert canonical(saved.meta) == canonical(cfg)
    manifest = {**cfg['horizon_study'], 'run_id': run, 'scenario': scenario, 'capped': capped,
                'demand_twh': cfg['nigeria_study']['annual_demand_twh'],
                'gas_availability': cfg['nigeria_study']['new_gas_availability'],
                'gas_quote_usd_per_mmbtu': cfg['nigeria_study']['gas_usd_per_mmbtu'],
                'cap_tco2': cfg['co2']['limit'], 'solving': cfg['solving'],
                'real_wacc': {k:v['rate'] for k,v in cfg['costs']['discountrate_groups'].items()},
                'files': {k: {'path':str(p.relative_to(ROOT)),'sha256':sha(p)} for k,p in
                          [('prepared',input_path),('physical',physical),('config',cfg_file),
                           ('raw_costs',raw_path),('processed_costs',folder/'costs_processed.csv'),
                           *((k,ROOT/v) for k,v in case['inputs'].items() if k != 'physical'),
                           *([('cap_reference_metrics',reference_metrics)] if reference_metrics else [])]},
                'result_path': str(result_path.relative_to(ROOT))}
    manifest['case_spec'] = case
    save(folder/'prepared_manifest.json',manifest)


class NumericalAuditError(RuntimeError):
    pass


def solve(folder):
    import solve_network as solver

    manifest = json.loads((folder/'prepared_manifest.json').read_text())
    result = folder/'solved.nc'
    for entry in manifest['files'].values():
        if sha(ROOT/entry['path']) != entry['sha256']:
            raise ValueError(f"Input changed since preparation: {entry['path']}")
    attempts = []
    for label in ['default','tight']:
        attempt = folder/'attempts'/label
        attempt.mkdir(parents=True,exist_ok=True)
        n = pypsa.Network(folder/'prepared.nc')
        cfg = n.meta
        options = cfg['solving']['solver_options'][cfg['solving']['solver']['options']]
        if label == 'tight':
            options.update(manifest['case_spec']['settings']['numerical_retry'])
        solver.opts = ['1h']
        solver.snakemake = SimpleNamespace(config=cfg,params=SimpleNamespace(policy_config=cfg['policy_config']))
        n = solver.prepare_network(n,cfg['solving']['options'],cfg['solving']['options'])
        record = {'attempt':label,'solver_options':options}
        try:
            with chdir(attempt):
                n = solver.solve_network(n,cfg,cfg['solving'],log_fn=str(attempt/'solver.log'))
            record['termination'] = n.meta['solver_result']
            n.export_to_netcdf(attempt/'solved.nc')
            record['sha256'] = sha(attempt/'solved.nc')
            attempts.append(record)
            manifest.update(numerical_retry=label=='tight',attempts=attempts)
            # Verify the exact serialized output that will be published by the rule.
            n = pypsa.Network(attempt/'solved.nc')
            check = summarize(n,manifest,attempt/'solved.nc',folder)
            from audit_nigeria_four_horizon import fixed_checks, solved_inputs
            prepared = pypsa.Network(folder/'prepared.nc')
            solved_inputs(prepared,n)
            fixed_checks(n,prepared,check,folder,manifest)
            shutil.copyfile(attempt/'solved.nc',folder/'solved.pending.nc')
            os.replace(folder/'solved.pending.nc',result)
            record['audit_pass'] = True
            save(folder/'manifest.json',manifest)
            save(folder/'metrics.json',check)
            save(folder/'attempts.json',attempts)
            return
        except (NumericalAuditError,ValueError,AssertionError,RuntimeError) as exc:
            record['error'] = str(exc)
            if record not in attempts:
                attempts.append(record)
            save(folder/'attempts.json',attempts)
            # An optimal attempt that misses a numerical gate can benefit from a
            # tighter retry. Never retry a reported infeasibility with relaxed constraints.
            if label == 'tight' or 'termination' not in record:
                raise


def summarize(n,manifest,result_path,folder):
    year,scenario,capped = (manifest[k] for k in ['model_year','scenario','capped'])
    report = extract_metrics(n)
    w = n.snapshot_weightings.generators
    gas = n.generators.index[n.generators.carrier.isin(GAS)]
    fuel = n.generators_t.p[gas].div(n.generators.loc[gas,'efficiency']).mul(w,axis=0).sum()
    load = n.loads_t.p_set.sum(axis=1)
    bat = n.storage_units.index[n.storage_units.carrier.eq('battery')]
    charge = n.storage_units_t.p_store.reindex(columns=bat).mul(w,axis=0).sum().sum()
    discharge = n.storage_units_t.p_dispatch.reindex(columns=bat).mul(w,axis=0).sum().sum()
    report.update(model_year=year,weather_year=manifest['weather_year'],scenario=scenario,capped=capped,
                  technology_cost_case=manifest['technology_cost_case'],
                  run_id=manifest['run_id'],solved_sha256=sha(result_path),solver_status='optimal',
                  gas_use_twh_hhv=float(fuel.sum()/1e6),peak_demand_gw=float(load.max()/1e3),
                  load_factor=float(load.mul(w).sum()/w.sum()/load.max()),
                  battery_power_gw=float(n.storage_units.loc[bat,'p_nom_opt'].sum()/1e3),
                  battery_charge_twh=float(charge/1e6),battery_loss_twh=float((charge-discharge)/1e6),
                  emissions_t_per_mwh_served=float(report['emissions_mt']/report['served_twh']),
                  prepared_sha256=manifest['files']['prepared']['sha256'])
    for group in ['nominal_wacc','real_wacc']:
        report.update({f'{group}_{k}':v for k,v in manifest[group].items()})
    for tech, values in n.generators.groupby('carrier'):
        if tech not in ['load','load shedding']:
            report[f'retained_{tech}_gw'] = float(values.p_nom.sum()/1e3)
            report[f'available_{tech}_gw'] = float((values.p_nom*values.p_max_pu).sum()/1e3) if tech in GAS else np.nan
    report['retained_hydro_gw'] = float(n.storage_units.loc[n.storage_units.carrier.eq('hydro'),'p_nom'].sum()/1e3)
    c = pd.read_csv(folder/'costs_processed.csv',index_col=0)
    additions = (n.generators.p_nom_opt-n.generators.p_nom).clip(lower=0).where(n.generators.p_nom_extendable,0)
    investment = float((additions*n.generators.carrier.map(c.investment).fillna(0)).sum())
    investment += (c.at['battery inverter','investment']*report['battery_power_gw']
                   +c.at['battery storage','investment']*report['battery_energy_gwh'])*1e3
    investment += report['line_expansion_gw_km']*1e3*c.at['HVAC overhead','investment']
    report['new_investment_expenditure_usd'] = float(investment)
    assert np.isclose(report['emissions_mt'],report['gas_use_twh_hhv']*n.carriers.at['gas_steam','co2_emissions'],rtol=0,atol=1e-8)
    assert np.isclose(report['demand_twh'],manifest['demand_twh'],rtol=0,atol=1e-8)
    if not manifest['case_spec']['historical']:
        assert report['unserved_twh'] == 0
        check = audit_network(n,manifest['run_id'])
        save(folder/'physical_checks.json',check)
        if not check['numerical_pass']:
            save(folder/'failure.json',{'exception':'Post-solve physical tolerance failure','checks':check})
            raise NumericalAuditError(check)
    monthly = n.generators_t.p.mul(w,axis=0).T.groupby(n.generators.carrier).sum().T
    if len(n.storage_units):
        monthly['hydro'] = n.storage_units_t.p_dispatch.loc[:,n.storage_units.carrier.eq('hydro')].mul(w,axis=0).sum(axis=1)
    if year == 2024:
        observed = historical_series(ROOT/manifest['case_spec']['inputs']['historical_observations'])
        monthly = monthly.join(observed[['tcn_generation_mw','tcn_hydro_mw','tcn_delivered_proxy_mw']])
    monthly.resample('ME').sum().div(1e6).to_csv(folder/'monthly_twh.csv')
    supply = n.generators_t.p.loc[load.idxmax()].groupby(n.generators.carrier).sum()
    report['peak_gas_gw'] = float(supply.reindex(GAS,fill_value=0).sum()/1e3)
    peak = {**supply.to_dict(), 'system_load_mw': float(load.max()),
            'net_storage_dispatch_mw': float(n.storage_units_t.p.loc[load.idxmax()].sum()),
            'line_loss_mw': float(n.lines_t.p0.loc[load.idxmax()].sum()+n.lines_t.p1.loc[load.idxmax()].sum())}
    save(folder/'peak_hour_balance.json',{'timestamp':str(load.idxmax()),'power_mw':peak})
    pd.DataFrame({'load_mw':load.groupby(level=0).sum()}).to_csv(folder/'hourly_total_load.csv')
    n.loads_t.p_set.mul(w,axis=0).sum().div(1e6).rename('twh').to_csv(folder/'nodal_annual_load.csv')
    n.generators.loc[gas,['bus','carrier','p_nom','p_nom_opt','p_max_pu']].assign(fuel_mwh_hhv=fuel).to_csv(folder/'gas_sites.csv')
    n.lines[['bus0','bus1','length','s_nom','s_nom_opt']].assign(
        expansion_mva=n.lines.s_nom_opt-n.lines.s_nom).to_csv(folder/'corridors.csv')
    renewable = n.generators.carrier.isin(['solar','onwind'])
    n.generators.loc[renewable,['bus','carrier','p_nom','p_nom_opt','p_nom_max']].to_csv(folder/'renewable_potential.csv')
    manifest.update(solved_sha256=report['solved_sha256'],solver_termination=n.meta['solver_result'])
    print(json.dumps({k:report[k] for k in ['run_id','demand_twh','planning_supply_cost_usd','renewable_share','emissions_mt','unserved_twh']}))

    return report


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['prepare','solve'])
    parser.add_argument('--directory',type=Path,required=True)
    parser.add_argument('--case-json')
    parser.add_argument('--reference-metrics',type=Path)
    args = parser.parse_args()
    directory = args.directory.absolute()
    if args.stage == 'prepare':
        prepare(json.loads(args.case_json),directory,args.reference_metrics.absolute() if args.reference_metrics else None)
    else:
        solve(directory)
