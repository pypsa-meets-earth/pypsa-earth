"""Render tables and figures from the selected authoritative Snakemake manifests."""
import argparse
import sys
import re
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'scripts'))
from nigeria_four_horizon import (
    ROOT, DATA, PILOT, HIST, HIST_ORIGINAL, PREP, GAS, pd, np, pypsa, sha,
    historical_series, fleet, save, json,
)
from nigeria_model_config import output_root


def dispatch(n):
    weights = n.snapshot_weightings.generators
    generation = n.generators_t.p.mul(weights,axis=0).T.groupby(n.generators.carrier).sum().T
    generation['hydro'] = n.storage_units_t.p_dispatch.loc[:,n.storage_units.carrier.eq('hydro')].mul(weights,axis=0).sum(axis=1)
    return generation


def historical():
    historical_ids = [key for key in CASE_IDS if SPECS[key]['historical']]
    if not historical_ids:
        return
    case = CASE_ROOT/historical_ids[0]
    m = json.loads((case/'manifest.json').read_text())
    original = pypsa.Network(HIST_ORIGINAL)
    revised = pypsa.Network(ROOT/m['result_path'])
    observations = ROOT/m['case_spec']['inputs']['historical_observations']
    obs = historical_series(observations)
    source = pd.read_csv(ROOT/'resources/nigeria_2024_validation/demand_profiles.csv',index_col=0)
    trace = []
    for filename in ['elec.nc','elec_s.nc','elec_s_10.nc','elec_s_10_ec.nc',HIST.name]:
        n = pypsa.Network(HIST.parent/filename)
        load = n.get_switchable_as_dense('Load','p_set')
        trace.append({'file':filename,'snapshots':len(n.snapshots),'weighted_hours':n.snapshot_weightings.generators.sum(),
                      'raw_twh':load.sum().sum()/1e6,'weighted_twh':load.mul(n.snapshot_weightings.generators,axis=0).sum().sum()/1e6})
    pd.DataFrame(trace).to_csv(OUT/'historical_demand_trace.csv',index=False)
    save(OUT/'historical_data_provenance.json',{
        'raw_demand_profile_cache_rows':len(source),'raw_demand_cache_twh':float(source.sum().sum()/1e6),
        'raw_demand_cache_sha256':sha(ROOT/'resources/nigeria_2024_validation/demand_profiles.csv'),
        'tcn_hour_count':len(obs),'tcn_collapse_hours_reinstated':int(obs.reinstated_collapse_hour.sum()),
        'historical_observations_sha256':sha(observations),
        'historical_sources':'TCN processed 2024 generation and loss factors, NERC 2024 sec. 7.1 and Table D.4',
        'demcast_cache_key':'2030 projection with 2024 weather; original scale 1',
    })
    monthly = {}
    summaries = {}
    shed_by_bus = []
    for label,n in [('original',original),('revised',revised)]:
        gen = dispatch(n)
        actual = gen.drop(columns=['load','load shedding'],errors='ignore')
        gas = n.generators.index[n.generators.carrier.isin(GAS)]
        total = actual.sum(axis=1)
        hydro = actual.hydro
        shed = gen.reindex(columns=['load','load shedding'],fill_value=0).sum(axis=1)
        shed_ids = n.generators.index[n.generators.carrier.isin(['load','load shedding'])]
        bus_shed = n.generators_t.p[shed_ids].mul(n.snapshot_weightings.generators,axis=0).sum()/1e6
        shed_by_bus.append(bus_shed.groupby(n.generators.bus).sum().rename(label))
        load = n.get_switchable_as_dense('Load','p_set').sum(axis=1)
        w = n.snapshot_weightings.generators
        available = n.get_switchable_as_dense('Generator','p_max_pu')[gas].mul(n.generators.loc[gas,'p_nom'],axis=1)
        monthly[label+' grid generation'] = total.resample('ME').sum()/1e6
        monthly[label+' hydro'] = hydro.resample('ME').sum()/1e6
        monthly[label+' gas'] = actual.reindex(columns=GAS,fill_value=0).sum(axis=1).resample('ME').sum()/1e6
        monthly[label+' unserved'] = shed.resample('ME').sum()/1e6
        table = n.generators.loc[gas]
        hydro_capacity = n.storage_units.loc[n.storage_units.carrier.eq('hydro'),'p_nom'].sum()
        summaries[label] = {
            'annual_grid_generation_twh':total.sum()/1e6,
            'gas_twh':actual.reindex(columns=GAS,fill_value=0).sum().sum()/1e6,
            'hydro_twh':hydro.sum()/1e6,'gas_share':actual.reindex(columns=GAS,fill_value=0).sum().sum()/total.sum(),
            'hydro_share':hydro.sum()/total.sum(),
            'requested_load_twh':load.mul(w).sum()/1e6,'unserved_twh':shed.sum()/1e6,
            'peak_load_gw':load.max()/1e3,'peak_generation_gw':(total/w).max()/1e3,
            'gas_installed_gw':table.p_nom.sum()/1e3,'gas_available_gw':available.sum(axis=1).mul(w).sum()/w.sum()/1e3,
            'hydro_installed_gw':hydro_capacity/1e3,'weighted_hours':w.sum(),
            'gas_steam_twh':gen.get('gas_steam',pd.Series(0.,index=gen.index)).sum()/1e6,
            'CCGT_twh':gen.CCGT.sum()/1e6,'OCGT_twh':gen.OCGT.sum()/1e6,
            'gas_use_twh_hhv': n.generators_t.p[gas].div(n.generators.loc[gas,'efficiency']).mul(w,axis=0).sum().sum()/1e6,
        }
    monthly['TCN grid generation'] = obs.tcn_generation_mw.resample('ME').sum()/1e6
    monthly['TCN hydro'] = obs.tcn_hydro_mw.resample('ME').sum()/1e6
    monthly['TCN delivered proxy'] = obs.tcn_delivered_proxy_mw.resample('ME').sum()/1e6
    monthly = pd.DataFrame(monthly)
    pd.concat(shed_by_bus,axis=1).to_csv(OUT/'historical_shedding_by_bus.csv')
    monthly.to_csv(OUT/'historical_monthly_twh.csv')
    nerc = pd.read_csv(PILOT/'nerc_2024_availability.csv').iloc[:-1]
    nerc_gas = nerc.loc[~nerc.nerc_name.isin(['kainji_1','jebba_1','shiroro_1','dadin-kowa_1','zungeru_1'])]
    tcn_grid = obs.tcn_generation_mw.sum()/1e6
    tcn_hydro = obs.tcn_hydro_mw.sum()/1e6
    summaries['TCN'] = {'annual_grid_generation_twh':tcn_grid,'hydro_twh':tcn_hydro,
                        'hydro_share':tcn_hydro/tcn_grid,'requested_load_twh':obs.tcn_delivered_proxy_mw.sum()/1e6,
                        'peak_load_gw':obs.tcn_delivered_proxy_mw.max()/1e3,
                        'peak_generation_gw':obs.tcn_generation_mw.max()/1e3,'weighted_hours':len(obs)}
    summaries['NERC'] = {'annual_grid_generation_twh':37.0937,'gas_twh':25.621,'hydro_twh':10.782,
                         'gas_share':25.621/37.0937,'hydro_share':10.782/37.0937,
                         'gas_installed_gw':nerc_gas.installed_mw.sum()/1e3,
                         'gas_available_gw':nerc_gas.available_mw.sum()/1e3,'hydro_installed_gw':2.678}
    source_text = (ROOT/'data/nigeria_2030_revision_20261207/sources/NERC_2024_Annual_Report.txt').read_text()
    section = source_text.split('Table D.5: Plant Share of Total Electricity Output (2021-2024)')[-1].split('Total            37,093')[0]
    nerc_plant = {}
    for line in section.splitlines():
        match = re.match(r'^\s+([A-Za-z][A-Za-z _-]*_\d)\s+([0-9,]+)\s+',line)
        if match:
            name,gwh = match.groups()
            nerc_plant[name.lower().replace(' ','_')] = float(gwh.replace(',',''))/1e3
    plant_table = fleet(ROOT/m['case_spec']['inputs']['fleet'])
    plant_table = plant_table[plant_table.revised_technology.isin(GAS)].copy()
    plant_table['NERC_TWh_D5'] = plant_table.nerc_name.map(nerc_plant)
    plant_table['TCN_TWh'] = plant_table.Name.map(obs.select_dtypes('number').sum()/1e6)
    plant_table['model_TWh'] = ('existing '+plant_table.Name).map(revised.generators_t.p.sum()/1e6)
    fields = ['Name','revised_technology','NERC_TWh_D5','TCN_TWh','model_TWh','revised_mw','revised_available_mw']
    plant_table[fields].to_csv(OUT/'historical_gas_plant_comparison.csv',index=False)
    plant_table.groupby('revised_technology')[['NERC_TWh_D5','TCN_TWh','model_TWh']].sum().to_csv(OUT/'historical_gas_technology_comparison.csv')
    pd.DataFrame(summaries).to_csv(OUT/'historical_comparison.csv')
    fig,axes=plt.subplots(2,1,figsize=(9,6),sharex=True)
    for ax, measure, title in zip(axes,['grid generation','hydro'],['Primary generation','Hydro generation']):
        for series in ['TCN','original','revised']:
            ax.plot(monthly.index,monthly[f'{series} {measure}'],marker='o',label=series.capitalize())
        ax.set(ylabel='TWh / month',title=title)
        ax.grid(alpha=.2)
    axes[0].legend(frameon=False,ncol=3)
    fig.autofmt_xdate()
    fig.tight_layout()
    fig.savefig(OUT/'historical_dispatch.png',dpi=145)
    plt.close(fig)


def collect():
    rows=[]
    for key in CASE_IDS:
        path = CASE_ROOT/key/'metrics.json'
        m = json.loads(path.read_text())
        manifest = json.loads((path.parent/'manifest.json').read_text())
        assert m['solved_sha256']==manifest['solved_sha256'] and m['run_id']==manifest['run_id']
        m['technology_cost_case'] = manifest['technology_cost_case']
        m['preliminary_battery_simplification'] = m['model_year'] > 2030 and m['technology_cost_case'] == 'ATB 2025 Moderate ratios'
        rows.append(m)
    all_cases = pd.DataFrame(rows).sort_values(['model_year','capped','nominal_wacc_renewable'])
    all_cases.to_csv(OUT/'results.csv',index=False)
    executions = []
    for key in CASE_IDS:
        path = CASE_ROOT/key/'manifest.json'
        manifest = json.loads(path.read_text())
        case = path.parent
        status = ('reported' if (case/'metrics.json').exists() else 'failed numerical or solver checks'
                  if (case/'failure.json').exists() else 'solved pending read-back audit'
                  if (ROOT/manifest['result_path']).exists() else 'prepared')
        executions.append({**{k:manifest.get(k) for k in ['model_year','scenario','capped','run_id','technology_cost_case']},
                           'status':status,'manifest':str(path.relative_to(ROOT))})
    pd.DataFrame(executions).to_csv(OUT/'execution_status.csv',index=False)
    all_cases = all_cases[~all_cases.preliminary_battery_simplification]
    assert not all_cases.duplicated(['model_year','scenario','capped']).any()
    scenarios = ['commercial','reform','blended','adverse']
    eligible = all_cases.model_year.ne(2024)&all_cases.scenario.isin(scenarios)
    core = all_cases[eligible&~all_cases.capped].copy()
    fin = []
    mitigation = []
    for row in all_cases[all_cases.model_year.ne(2024)].to_dict('records'):
        year = row['model_year']
        ref = all_cases[(all_cases.model_year.eq(year))&all_cases.scenario.eq('commercial')&~all_cases.capped]
        if len(ref)==0:
            continue
        ref = ref.iloc[0]
        if not row['capped'] and row['scenario'] != 'commercial':
            delta = {k:row.get(k,0.)-ref.get(k,0.) for k in
                     ['planning_supply_cost_usd','planning_cost_per_served_mwh','new_solar_gw','new_onwind_gw',
                      'new_CCGT_gw','new_OCGT_gw','battery_energy_gwh','emissions_mt','gas_use_twh_hhv']}
            delta['renewable_share_pp'] = 100*(row['renewable_share']-ref.renewable_share)
            delta['cost_change_percent'] = 100*delta['planning_supply_cost_usd']/ref.planning_supply_cost_usd
            fin.append({'year':year,'scenario':row['scenario'],**delta})
        if row['capped']:
            uncapped = all_cases[(all_cases.model_year.eq(year))&all_cases.scenario.eq(row['scenario'])&~all_cases.capped]
            if len(uncapped)==0:
                continue
            uncapped=uncapped.iloc[0]
            avoided = uncapped.emissions_mt-row['emissions_mt']
            premium = row['planning_supply_cost_usd']-uncapped.planning_supply_cost_usd
            nonbinding = uncapped.emissions_mt < row['cap_mt']-1e-5
            if nonbinding and abs(premium)<=max(1,1e-5*uncapped.planning_supply_cost_usd):
                premium=0.
            mitigation.append({'year':year,'scenario':row['scenario'],'cap_mt':row['cap_mt'],
                               'nonbinding':nonbinding,'avoided_mt':avoided,'premium_usd':premium,
                               'premium_percent':100*premium/uncapped.planning_supply_cost_usd,
                               'premium_usd_mwh':premium/(1e6*row['served_twh']),
                               'average_abatement_usd_t':premium/(1e6*avoided) if avoided>1e-5 else np.nan,
                               'solver_cap_dual_usd_t':row.get('cap_shadow_usd_tco2',np.nan)})
    pd.DataFrame(fin).to_csv(OUT/'financing_comparison.csv',index=False)
    pd.DataFrame(mitigation).to_csv(OUT/'mitigation_comparison.csv',index=False)
    legacy = pd.read_csv(PILOT/'pilot_metrics.csv')
    compare = ['scenario','demand_twh','planning_supply_cost_usd','planning_cost_per_served_mwh',
               'replacement_system_cost_usd','emissions_mt','renewable_share','new_solar_gw','new_onwind_gw',
               'new_CCGT_gw','new_OCGT_gw','battery_energy_gwh','line_expansion_gw_km']
    legacy_fuel = []
    stocks = []
    for row in legacy.itertuples():
        n = pypsa.Network(ROOT/'results'/row.run_id/'networks'/PREP.name)
        gas = n.generators.index[n.generators.carrier.isin(GAS)]
        fuel = n.generators_t.p[gas].div(n.generators.loc[gas,'efficiency']).mul(n.snapshot_weightings.generators,axis=0)
        legacy_fuel.append(fuel.sum().sum()/1e6)
        capacity = n.generators.groupby('carrier').p_nom.sum()/1e3
        stocks.append({f'retained_{tech}_gw':capacity.get(tech,0.) for tech in [*GAS,'solar','onwind']} |
                      {'retained_hydro_gw':n.storage_units.loc[n.storage_units.carrier.eq('hydro'),'p_nom'].sum()/1e3})
    legacy['gas_use_twh_hhv'] = legacy_fuel
    legacy = pd.concat([legacy,pd.DataFrame(stocks)],axis=1)
    extras = ['gas_use_twh_hhv']+sorted(k for k in all_cases if k.startswith(('generation_','retained_')))
    comparison = pd.concat([legacy.reindex(columns=compare+extras).assign(version='legacy pilot'),
                           core[core.model_year.eq(2030)].reindex(columns=compare+extras).assign(version='revised')])
    comparison.to_csv(OUT/'2030_legacy_comparison.csv',index=False)
    fig,axes = plt.subplots(2,3,figsize=(12,7))
    series = [('renewable_share','Renewable generation (%)',100),
              ('planning_supply_cost_usd','Annual planning cost (USD bn)',1e-9),
              ('planning_cost_per_served_mwh','Planning cost (USD/MWh served)',1),
              ('new_solar_gw','New solar (GW)',1),('battery_energy_gwh','Battery capacity (GWh)',1),
              ('emissions_mt','CO₂ (Mt/year)',1)]
    prices = ['#28577e','#478c84','#a96033','#777777']
    for ax,(key,label,scale) in zip(axes.flat,series):
        for scenario,color in zip(scenarios,prices):
            x = core[core.scenario.eq(scenario)].sort_values('model_year')
            ax.plot(x.model_year,x[key]*scale,marker='o',linestyle='none' if scenario=='adverse' else '-',
                    label=scenario.title(),color=color)
        ax.set(ylabel=label,xticks=sorted(core.model_year.unique()))
        ax.grid(alpha=.2)
    axes[0,0].legend(frameon=False,fontsize=8)
    fig.suptitle('Nigeria electricity financing across independent model years')
    fig.tight_layout()
    fig.savefig(OUT/'financing_by_year.png',dpi=145)
    plt.close(fig)
    fig,axes = plt.subplots(1,2,figsize=(10,4))
    for axis, techs in zip(axes,[['solar','onwind'],['CCGT','OCGT']]):
        x = core.copy().sort_values(['model_year','nominal_wacc_renewable'])
        names = [f'{r.model_year} · {r.scenario}' for r in x.itertuples()]
        base = np.zeros(len(x))
        for tech in techs:
            values = x[f'new_{tech}_gw'].fillna(0)
            axis.bar(range(len(x)),values,bottom=base,label=tech)
            base += values.to_numpy()
        axis.set(ylabel='New capacity (GW)',xticks=range(len(x)),xticklabels=names)
        axis.tick_params(axis='x',rotation=65,labelsize=7)
        axis.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT/'new_capacity_by_year.png',dpi=145)
    plt.close(fig)
    if mitigation:
        frame=pd.DataFrame(mitigation)
        fig,axes=plt.subplots(1,2,figsize=(8,3.5))
        labels=frame.year.astype(str)+' '+frame.scenario
        for ax,key,title in zip(axes,['premium_usd_mwh','average_abatement_usd_t'],['Annual premium (USD/MWh served)','Average abatement (USD/tCO₂)']):
            ax.barh(labels,frame[key],color='#478c84')
            ax.set_title(title,fontsize=10)
        fig.tight_layout()
        fig.savefig(OUT/'mitigation_costs.png',dpi=145)
        plt.close(fig)
    diagnostics_2045(core)


def diagnostics_2045(core):
    rows,gas_rows,line_rows,potential_rows,peak_rows = [],[],[],[],[]
    for r in core[core.model_year.eq(2045)].itertuples():
        folder = CASE_ROOT/r.run_id
        gas = pd.read_csv(folder/'gas_sites.csv')
        gas = gas[gas.Generator.str.endswith(' new')].copy()
        gas['added_gw'] = (gas.p_nom_opt-gas.p_nom)/1e3
        clustered = gas.groupby('bus').added_gw.sum().sort_values(ascending=False)
        gas_rows.append(gas.assign(scenario=r.scenario))
        line = pd.read_csv(folder/'corridors.csv')
        line['expansion_percent'] = 100*line.expansion_mva/line.s_nom
        line_rows.append(line.assign(scenario=r.scenario))
        potential = pd.read_csv(folder/'renewable_potential.csv')
        potential['capacity_utilization_percent'] = 100*potential.p_nom_opt/potential.p_nom_max.replace(0,np.nan)
        potential_rows.append(potential.assign(scenario=r.scenario))
        peak_path = folder/'peak_hour_balance.json'
        if peak_path.exists():
            peak = json.loads(peak_path.read_text())
            peak_rows.append({'scenario':r.scenario,'peak_timestamp':peak['timestamp'],**peak['power_mw']})
        rows.append({'scenario':r.scenario,'gas_thermal_twh_hhv':r.gas_use_twh_hhv,
                     'illustrative_gas_bcf_day':r.gas_use_twh_hhv/(.29307107*1.037*365),
                     'gas_capacity_added_gw':clustered.sum(),'top_bus':clustered.index[0],
                     'top_bus_share':clustered.iloc[0]/clustered.sum(),
                     'top_two_bus_share':clustered.iloc[:2].sum()/clustered.sum(),
                     'battery_gw':r.battery_power_gw,'battery_gwh':r.battery_energy_gwh,
                     'line_expansion_gva_km':r.line_expansion_gw_km,
                     'peak_gw':r.peak_demand_gw,'new_investment_usd':r.new_investment_expenditure_usd})
    if not rows:
        return
    pd.DataFrame(rows).to_csv(OUT/'2045_scale.csv',index=False)
    gas = pd.concat(gas_rows)
    gas.to_csv(OUT/'2045_gas_by_site.csv',index=False)
    line = pd.concat(line_rows)
    line.to_csv(OUT/'2045_transmission_by_corridor.csv',index=False)
    pd.concat(potential_rows).to_csv(OUT/'2045_renewable_potential.csv',index=False)
    pd.DataFrame(peak_rows).to_csv(OUT/'2045_peak_balance.csv',index=False)
    line['corridor'] = line.bus0+' to '+line.bus1
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    gas.pivot_table(index='bus',columns='scenario',values='added_gw',aggfunc='sum').plot.bar(ax=axes[0],rot=20)
    line.pivot(index='corridor',columns='scenario',values='expansion_mva').div(1e3).plot.bar(ax=axes[1],rot=60)
    axes[0].set(title='2045 gas additions by bus',ylabel='GW',xlabel='')
    axes[1].set(title='2045 transmission reinforcement',ylabel='Added GVA',xlabel='')
    fig.tight_layout()
    fig.savefig(OUT/'2045_physical_diagnostics.png',dpi=145)
    plt.close(fig)


def source_register():
    pd.DataFrame([{'case':key,'model_year':spec['model_year'],'scenario':spec['scenario'],
                   'demand_twh':spec['horizon'].get('demand_twh'),'budget':spec['budget'],
                   'planned_nominal_wacc':spec['settings']['nominal_wacc']}
                  for key,spec in SPECS.items()]).to_csv(OUT/'scenario_catalogue.csv',index=False)
    fleet(ROOT/next(iter(SPECS.values()))['inputs']['fleet']).to_csv(OUT/'plant_inventory.csv',index=False)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--authoritative',type=Path,required=True)
    parser.add_argument('--cases',required=True)
    args = parser.parse_args()
    output_root({'output_root':str(args.authoritative)})
    SPECS = json.loads(args.cases)
    CASE_IDS = list(SPECS)
    CASE_ROOT = (args.authoritative/'cases').absolute()
    OUT = (args.authoritative/'report').absolute()
    OUT.mkdir(parents=True,exist_ok=True)
    source_register()
    historical()
    collect()
    save(OUT/'complete.json',{'cases':CASE_IDS,'case_manifest_sha256':{
        key:sha(CASE_ROOT/key/'manifest.json') for key in CASE_IDS}})
