"""Read-only checks of the archived networks and isolated 2030 pilots."""
from nigeria_2030_revision import *
from process_cost_data import annuity


def audit_network(n, label):
    w=n.snapshot_weightings.generators
    load=n.get_switchable_as_dense('Load','p_set')
    residual=pd.DataFrame(0.,index=n.snapshots,columns=n.buses.index)
    for table,panel,sign in [(n.generators,n.generators_t.p.mul(n.generators.sign,axis=1),1),
                             (n.loads,load,-1),(n.storage_units,n.storage_units_t.p,1)]:
        grouped=panel.T.groupby(table.bus).sum().T
        residual=residual.add(sign*grouped,fill_value=0)
    for side in ['0','1']:
        flow=n.lines_t['p'+side].T.groupby(n.lines['bus'+side]).sum().T
        residual=residual.sub(flow,fill_value=0)
    b=n.storage_units.index[n.storage_units.carrier=='battery']
    charge=n.storage_units_t.p_store[b]
    discharge=n.storage_units_t.p_dispatch[b]
    simultaneous=np.minimum(charge,discharge)
    sw=n.snapshot_weightings.stores
    soc=n.storage_units_t.state_of_charge[b]
    previous=soc.shift(1);previous.iloc[0]=soc.iloc[-1]
    retention=pd.DataFrame(np.power(1-n.storage_units.loc[b,'standing_loss'].to_numpy()[None,:],sw.to_numpy()[:,None]),index=n.snapshots,columns=b)
    implied=previous*retention+(charge.mul(n.storage_units.loc[b,'efficiency_store'],axis=1)-discharge.div(n.storage_units.loc[b,'efficiency_dispatch'],axis=1)).mul(sw,axis=0)
    ceiling=n.get_switchable_as_dense('Generator','p_max_pu').mul(n.generators.p_nom_opt,axis=1)
    bound_excess=float((n.generators_t.p-ceiling).max().max())
    cyclic_error=float((soc-implied).abs().max().max())
    r={'case':label,'buses':len(n.buses),'snapshots':len(n.snapshots),'weighted_hours':float(w.sum()),
       'demand_twh':float(load.mul(w,axis=0).sum().sum()/1e6),'peak_mw':float(load.sum(axis=1).max()),
       'load_factor':float(load.mul(w,axis=0).sum().sum()/w.sum()/load.sum(axis=1).max()),
       'nodal_balance_max_mw':float(residual.abs().max().max()),'generator_upper_bound_excess_mw':bound_excess,
       'battery_soc_equation_max_mwh':cyclic_error,
       'battery_simultaneous_max_mw':float(simultaneous.max().max()),
       'battery_simultaneous_mwh':float(simultaneous.mul(w,axis=0).sum().sum()),
       'battery_all_cyclic':bool(n.storage_units.loc[b,'cyclic_state_of_charge'].all()),
       'battery_duration_h':sorted(n.storage_units.loc[b,'max_hours'].unique().tolist()),
       'gas_sites':int((n.generators.carrier.isin(['CCGT','OCGT']) & n.generators.p_nom_extendable).sum()),
       'unbounded_gas_candidates':int((n.generators.carrier.isin(['CCGT','OCGT']) & n.generators.p_nom_extendable & np.isinf(n.generators.p_nom_max)).sum()),
       'unbounded_lines':int((n.lines.s_nom_extendable & np.isinf(n.lines.s_nom_max)).sum()),
       'reserve_constraint_active':bool(n.meta['electricity'].get('operational_reserve',{}).get('activate')),
       'line_losses_twh':float((n.lines_t.p0.sum(axis=1)+n.lines_t.p1.sum(axis=1)).mul(w).sum()/1e6)}
    r['numerical_pass']=r['nodal_balance_max_mw']<=.001 and bound_excess<=.001 and cyclic_error<=.001
    return r


def inputs():
    n=pypsa.Network(PREP)
    c=costs(n.meta)
    c.to_csv(OUT/'processed_B2_costs.csv')
    coefficients=[]
    for component in ['Generator','StorageUnit','Line']:
        table=n.df(component).copy()
        table.to_csv(OUT/f'prepared_{component}_inventory.csv')
        for name,row in table.iterrows():
            # Clustered line length already includes the routing factor; preparation
            # calls update_transmission_costs with its default factor of one.
            if component=='Line':expected=c.at['HVAC overhead','capital_cost']*row.length
            elif row.carrier=='hydro' and not row.p_nom_extendable:expected=0.
            else:expected=c.at[row.carrier,'capital_cost']
            coefficients.append({'component':component,'name':name,'carrier':row.carrier,'actual':row.capital_cost,
                                 'expected':expected,'difference':row.capital_cost-expected})
    pd.DataFrame(coefficients).to_csv(OUT/'coefficient_checks.csv',index=False)
    assert np.allclose(pd.DataFrame(coefficients).actual,pd.DataFrame(coefficients).expected,rtol=1e-10,atol=1e-6)
    # Explicitly expose component FOM and annualization, including separate battery lifetimes.
    techs=['solar','onwind','CCGT','OCGT','battery storage','battery inverter','hydro','HVAC overhead']
    rows=c.loc[techs,['investment','FOM','lifetime','discount rate','capital_cost','efficiency','fuel','marginal_cost']].copy()
    rows['annual_monetary_fom']=rows.investment*rows.FOM/100
    rows['crf']=annuity(rows.lifetime,rows['discount rate'])
    rows['reconstructed']=rows.investment*rows.crf+rows.annual_monetary_fom
    rows.to_csv(OUT/'annualization_checks.csv')
    assert np.allclose(rows.capital_cost,rows.reconstructed,rtol=1e-10,atol=1e-6)
    save(OUT/'prepared_input_summary.json',{'nigeria_audit':n.meta.get('nigeria_audit'),'gas_supply_ceiling':None,
        'solver':n.meta['solving'],'weather_start':str(n.snapshots[0]),'weather_end':str(n.snapshots[-1]),
        'no_reserve_or_outage_reliability_claim':True})


def archive_checks():
    stored=pd.read_csv(ARCHIVE).set_index('scenario')
    rows=[];checks=[]
    for code in ['B1','B2','C06','D2','C01','C11']:
        n=pypsa.Network(ROOT/f'results/nigeria_final_v1_{code}/networks/{NAME}')
        m=extract_metrics(n);rows.append(m)
        a=audit_network(n,'archive_'+code);checks.append(a)
        for k in ['objective_usd','planning_supply_cost_usd','replacement_system_cost_usd','emissions_mt','demand_twh','new_solar_gw']:
            assert np.isclose(m[k],stored.loc[code,k],rtol=1e-8,atol=1e-5),(code,k)
    pd.DataFrame(rows).to_csv(OUT/'archive_reextracted_metrics.csv',index=False)
    pd.DataFrame(checks).to_csv(OUT/'archive_physical_checks.csv',index=False)
    assert all(x['numerical_pass'] for x in checks)
    # B2 and C06 have identical prepared physical and cost tables (metadata differ).
    a=pypsa.Network(ROOT/f'networks/nigeria_final_v1_B2/{NAME}')
    b=pypsa.Network(ROOT/f'networks/nigeria_final_v1_C06/{NAME}')
    for comp in ['Bus','Generator','Line','StorageUnit','Load','Carrier']:
        pd.testing.assert_frame_equal(a.df(comp).sort_index(),b.df(comp).sort_index())
        for attr in a.pnl(comp):pd.testing.assert_frame_equal(a.pnl(comp)[attr].sort_index(axis=1),b.pnl(comp)[attr].sort_index(axis=1))
    save(OUT/'archive_gate.json',{'selected_networks_match_csv':True,'B2_C06_prepared_tables_equal':True})


def pilots():
    (OUT/'pilot_gate.json').unlink(missing_ok=True)
    from verify_nigeria_2030_inputs import verify_inputs
    verify_inputs()
    rows=[];checks=[];changes=[]
    base=pypsa.Network(PREP)
    for p in sorted(OUT.glob('*_metrics.json')):
        m=json.loads(p.read_text());rows.append(m)
        n=pypsa.Network(ROOT/'results'/m['run_id']/'networks'/NAME)
        checks.append(audit_network(n,m['scenario']))
        candidate=pypsa.Network(ROOT/'networks'/m['run_id']/NAME)
        for component in ['Bus','Load','Generator','StorageUnit','Line','Carrier','GlobalConstraint']:
            a=base.df(component);b=candidate.df(component)
            for attr in a.columns.intersection(b.columns):
                if not a.index.equals(b.index):continue
                mask=~(a[attr].eq(b[attr]) | (a[attr].isna() & b[attr].isna()))
                if pd.api.types.is_numeric_dtype(a[attr]) and pd.api.types.is_numeric_dtype(b[attr]):
                    mask &= ~np.isclose(a[attr],b[attr],rtol=0,atol=1e-8,equal_nan=True)
                for name in a.index[mask]:changes.append({'case':m['scenario'],'component':component,'name':name,'attribute':attr,'old':a.at[name,attr],'new':b.at[name,attr]})
            for attr in base.pnl(component):
                if not base.pnl(component)[attr].equals(candidate.pnl(component)[attr]):
                    changes.append({'case':m['scenario'],'component':component,'name':'time series','attribute':attr,'old':'see prepared B2','new':'see pilot input'})
        if len(candidate.global_constraints):
            changes.append({'case':m['scenario'],'component':'GlobalConstraint','name':'CO2Limit','attribute':'constant','old':None,'new':candidate.global_constraints.at['CO2Limit','constant']})
    df=pd.DataFrame(rows).set_index('scenario')
    df.to_csv(OUT/'pilot_metrics.csv')
    pd.DataFrame(checks).to_csv(OUT/'pilot_physical_checks.csv',index=False)
    pd.DataFrame(changes).to_csv(OUT/'resolved_input_differences.csv',index=False)
    pairs=[]
    for case,ref in [('B2_gas85','B2_reproduction'),('B2_capex1450','B2_reproduction'),('L07_gas85','L07_reference'),('L07_capex1450','L07_reference'),('B2_cap30','B2_reproduction'),('B2_cap30_gas85','B2_cap30'),('B2_cap30_battery1468','B2_cap30')]:
        if case not in df.index or ref not in df.index:continue
        delta=df.loc[case,'planning_supply_cost_usd']-df.loc[ref,'planning_supply_cost_usd']
        pairs.append({'case':case,'reference':ref,'annual_cost_change_usd':delta,'annual_cost_change_pct':100*delta/df.loc[ref,'planning_supply_cost_usd'],
                      **{k+'_change':df.loc[case,k]-df.loc[ref,k] for k in ['new_solar_gw','new_CCGT_gw','new_OCGT_gw','battery_energy_gwh','emissions_mt']}})
    pd.DataFrame(pairs).to_csv(OUT/'pilot_impacts.csv',index=False)
    assert all(x['numerical_pass'] for x in checks)
    assert (df.unserved_twh==0).all()
    allowed={'Generator':{'capital_cost','p_max_pu'},'StorageUnit':{'capital_cost'},'GlobalConstraint':{'constant'}}
    for change in changes:
        assert change['attribute'] in allowed.get(change['component'],set()),change
        case=change['case'];attr=change['attribute']
        if attr=='p_max_pu':assert 'gas85' in case
        if attr=='capital_cost':assert case.startswith('L07') or 'capex1450' in case or 'battery1468' in case
    basecost=costs(base.meta)
    for case in ['B2_capex1450','L07_capex1450']:
        if case in df.index:
            cfg=yaml.safe_load((ROOT/'configs'/REV/f'{case}.yaml').read_text())
            cc=costs(cfg)
            assert np.isclose(cc.at['CCGT','investment']*cc.at['CCGT','FOM'],basecost.at['CCGT','investment']*basecost.at['CCGT','FOM'],rtol=1e-12)
    for case,ref in [('B2_capex1450','B2_reproduction'),('L07_capex1450','L07_reference'),('L07_reference','B2_reproduction')]:
        if case in df.index and ref in df.index:assert df.loc[case,'objective_usd']<=df.loc[ref,'objective_usd']+1
    for case in ['B2_cap30','B2_cap30_gas85','B2_cap30_battery1468']:
        if case in df.index:
            assert abs(df.loc[case,'emissions_mt']-.7*df.loc['B2_reproduction','emissions_mt'])<1e-5
            assert df.loc[case,'objective_usd']>=df.loc['B2_reproduction','objective_usd']-1
    save(OUT/'pilot_gate.json',{'cases':len(df),'physical_checks_pass':True,'zero_unserved_energy':True,
                             'only_allowed_inputs_changed':True,'capex_test_preserves_monetary_FOM':True,
                             'cost_direction_and_caps_pass':True})
    print(df[['objective_usd','new_solar_gw','new_CCGT_gw','battery_energy_gwh','emissions_mt']].to_string())


if __name__=='__main__':
    action=sys.argv[1]
    globals()[action]()
