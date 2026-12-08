"""Verify frozen 2030 pilot inputs without preparing or solving new networks.

All component cells, schemas, time series and metadata are checked against an
explicit case specification. Numeric table tolerance is absolute 1e-8, rtol=0;
this accommodates coefficient recomputation roundoff, not changed assumptions.
"""
from nigeria_2030_revision import *
from nigeria_results import canonical
from process_cost_data import annuity

CASES = {
    'B2_reproduction': {},
    'B2_gas85': {'gas': True},
    'B2_capex1450': {'capex': True},
    'L07_reference': {'low_wacc': True},
    'L07_gas85': {'low_wacc': True, 'gas': True},
    'L07_capex1450': {'low_wacc': True, 'capex': True},
    'B2_cap30': {'cap': True},
    'B2_cap30_gas85': {'cap': True, 'gas': True},
    'B2_cap30_battery1468': {'cap': True, 'battery': True},
}


def frame_equal(a, b, label):
    try:
        # NetCDF may reorder columns and drop their axis label on added tables.
        # Sorting still checks the complete row/column sets and every value.
        pd.testing.assert_frame_equal(a.sort_index().sort_index(axis=1),
                                      b.sort_index().sort_index(axis=1),
                                      check_names=False, check_exact=False, rtol=0, atol=1e-8)
    except AssertionError as exc:
        raise AssertionError(label) from exc


def verify_inputs():
    (OUT/'strict_input_gate.json').unlink(missing_ok=True)
    base = pypsa.Network(PREP)
    basecost = costs(base.meta)
    raw = pd.read_csv(ROOT / base.meta['costs']['input_file'])
    found = {p.name.removesuffix('_metrics.json') for p in OUT.glob('*_metrics.json')}
    assert found == set(CASES), (found, set(CASES))
    cap = .7 * json.loads((OUT/'B2_reproduction_metrics.json').read_text())['emissions_mt'] * 1e6
    records = []
    for case, spec in CASES.items():
        evidence = json.loads((OUT/f'{case}_inputs.json').read_text())
        metrics = json.loads((OUT/f'{case}_metrics.json').read_text())
        cfg = yaml.safe_load((ROOT/evidence['config']).read_text())
        assert sha(ROOT/evidence['config']) == evidence['config_sha256'], case
        assert sha(ROOT/evidence['prepared']) == evidence['prepared_sha256'], case
        assert sha(PREP) == evidence['source_sha256'], case
        assert sha(ROOT/cfg['costs']['input_file']) == evidence['cost_source_sha256'], case
        assert cfg['nigeria_study']['cost_source_sha256'] == evidence['cost_source_sha256'], case
        solved_path = ROOT/'results'/metrics['run_id']/'networks'/NAME
        assert sha(solved_path) == metrics['network_sha256'], case
        actual = pypsa.Network(ROOT/evidence['prepared'])
        expected = base.copy()
        expected_cfg = configuration(case, base.meta)
        expected_raw = raw.copy()
        if spec.get('low_wacc'):
            rate = 1.07/1.02-1
            for group in ['renewable', 'battery']:
                expected_cfg['costs']['discountrate_groups'][group]['rate'] = rate
            expected_cfg['nigeria_study'].update(nominal_renewable_wacc=.07, nominal_battery_wacc=.07)
            for tech in ['solar', 'onwind']:
                row = basecost.loc[tech]
                expected.generators.loc[expected.generators.carrier.eq(tech), 'capital_cost'] = row.investment*(annuity(row.lifetime, rate)+row.FOM/100)
        if spec.get('low_wacc') or spec.get('battery'):
            rate = (1.1468 if spec.get('battery') else 1.07)/1.02-1
            def annual(tech):
                row = basecost.loc[tech]
                return row.investment*(annuity(row.lifetime, rate)+row.FOM/100)
            ids = expected.storage_units.index[expected.storage_units.carrier.eq('battery')]
            expected.storage_units.loc[ids, 'capital_cost'] = annual('battery inverter') + expected.storage_units.loc[ids, 'max_hours']*annual('battery storage')
        if spec.get('battery'):
            expected_cfg['costs']['discountrate_groups']['battery']['rate'] = 1.1468/1.02-1
            expected_cfg['nigeria_study']['nominal_battery_wacc'] = .1468
        if spec.get('capex'):
            inv = expected_raw.technology.eq('CCGT') & expected_raw.parameter.eq('investment')
            fom = expected_raw.technology.eq('CCGT') & expected_raw.parameter.eq('FOM')
            assert inv.sum() == fom.sum() == 1
            expected_raw.loc[inv, 'value'] *= 1450/2100
            expected_raw.loc[fom, 'value'] *= 2100/1450
            expected_cfg['costs']['input_file'] = f'data/{REV}/costs_{case}.csv'
            expected_cfg['nigeria_study']['cost_source_sha256'] = evidence['cost_source_sha256']
            expected_cfg['revision_pilot']['capex_test'] = 'CCGT 1450/2100 times legacy real CAPEX; annual monetary FOM held fixed'
            row = basecost.loc['CCGT']
            expected.generators.loc[expected.generators.carrier.eq('CCGT'), 'capital_cost'] = row.investment*(1450/2100*annuity(row.lifetime, row['discount rate'])+row.FOM/100)
        if spec.get('gas'):
            ids = expected.generators.index[expected.generators.carrier.isin(['CCGT', 'OCGT']) & expected.generators.p_nom_extendable]
            assert len(ids) == 9
            expected.generators.loc[ids, 'p_max_pu'] = .85
            for name in ids.intersection(expected.generators_t.p_max_pu.columns):
                expected.generators_t.p_max_pu[name] = .85
            expected_cfg['nigeria_study']['new_gas_availability'] = .85
        if spec.get('cap'):
            expected.add('GlobalConstraint', 'CO2Limit', type='primary_energy', carrier_attribute='co2_emissions', sense='<=', constant=cap)
            expected_cfg['co2']['limit'] = cap
            expected_cfg['nigeria_study']['co2_cap_basis'] = '30% reduction from reproduced uncapped B2; shared pilot budget, not an NDC target'
            expected_cfg['revision_pilot']['frozen_cap_tco2'] = cap
        assert canonical(cfg) == canonical(expected_cfg), f'{case}: full config'
        assert canonical(actual.meta) == canonical(base.meta if case == 'B2_reproduction' else cfg), f'{case}: prepared metadata'
        assert canonical(evidence['solver']) == canonical(base.meta['solving']), case
        assert canonical(evidence['changes']) == canonical(cfg['revision_pilot']), case
        frame_equal(expected_raw, pd.read_csv(ROOT/cfg['costs']['input_file']), f'{case}: raw costs')
        pd.testing.assert_index_equal(expected.snapshots, actual.snapshots, exact=True)
        pd.testing.assert_frame_equal(expected.snapshot_weightings, actual.snapshot_weightings, check_exact=True)
        pd.testing.assert_index_equal(expected.investment_periods, actual.investment_periods)
        pd.testing.assert_frame_equal(expected.investment_period_weightings, actual.investment_period_weightings, check_exact=True)
        assert expected.all_components == actual.all_components
        for comp in sorted(expected.all_components):
            frame_equal(expected.df(comp), actual.df(comp), f'{case}: {comp} static')
            assert set(expected.pnl(comp)) == set(actual.pnl(comp)), (case, comp)
            for attr in expected.pnl(comp):
                pd.testing.assert_frame_equal(expected.pnl(comp)[attr], actual.pnl(comp)[attr], check_exact=True, obj=f'{case}: {comp}.{attr}')
        solved = pypsa.Network(solved_path)
        # The solver clips tiny availability/inflow entries in every case.
        # Verify the inputs embedded in the solved file after that shared step.
        solve_input = actual.copy()
        # PyPSA also derives electrical parameters and selects a slack bus.
        from pypsa.pf import calculate_dependent_values, find_bus_controls
        solve_input.determine_network_topology()
        calculate_dependent_values(solve_input)
        for sub_network in solve_input.sub_networks.obj:
            find_bus_controls(sub_network)
        threshold = cfg['solving']['options']['clip_p_max_pu']
        for panel in [solve_input.generators_t.p_max_pu, solve_input.generators_t.p_min_pu,
                      solve_input.storage_units_t.inflow]:
            panel.where(panel > threshold, other=0., inplace=True)
        pd.testing.assert_index_equal(solve_input.snapshots, solved.snapshots)
        pd.testing.assert_frame_equal(solve_input.snapshot_weightings, solved.snapshot_weightings, check_exact=True)
        for comp in sorted(solve_input.all_components - {'SubNetwork'}):
            attrs = solve_input.component_attrs[comp]
            input_attrs = attrs.index[attrs.status.str.startswith('Input')]
            columns = input_attrs.intersection(solve_input.df(comp).columns)
            frame_equal(solve_input.df(comp)[columns], solved.df(comp)[columns], f'{case}: solved {comp} inputs')
            for attr in input_attrs.intersection(list(solve_input.pnl(comp))):
                pd.testing.assert_frame_equal(solve_input.pnl(comp)[attr], solved.pnl(comp)[attr],
                                              check_exact=True, obj=f'{case}: solved {comp}.{attr}')
        solved_meta = copy.deepcopy(solved.meta)
        assert solved_meta.pop('solver_result') == {'status': 'ok', 'termination_condition': 'optimal'}, case
        assert canonical(solved_meta) == canonical(cfg), f'{case}: solved metadata'
        fresh = extract_metrics(solved)
        for key, value in fresh.items():
            saved = metrics[key]
            if isinstance(value, (float, int)):
                assert np.isclose(value, saved, rtol=1e-12, atol=1e-8, equal_nan=True), (case, key)
            else:
                assert value == saved, (case, key)
        records.append({'case': case, 'passed': True, 'components_checked': len(expected.all_components),
                        'snapshots': len(actual.snapshots), 'config_and_metadata_pass': True,
                        'raw_costs_pass': True, 'fingerprints_pass': True, 'reextracted_metrics_pass': True,
                        'optimal_termination': True, 'solved_inputs_pass': True,
                        'prepared_sha256': evidence['prepared_sha256'],
                        'solved_sha256': metrics['network_sha256']})
    pd.DataFrame(records).to_csv(OUT/'strict_input_checks.csv', index=False)
    save(OUT/'strict_input_gate.json', {'cases': len(records), 'passed': True,
        'absolute_static_numeric_tolerance': 1e-8, 'relative_tolerance': 0,
        'time_series_and_weights': 'exact', 'all_components_and_schemas': True,
        'full_config_and_metadata': True, 'raw_costs_and_file_hashes': True,
        'solved_metrics_reextracted': True,
        'solved_inputs_match_after_common_preprocessing': True,
        'reproduction_metadata_exception': 'Prepared reproduction is a byte-for-byte B2 copy; isolated YAML is used by the solver.'})
    print('Strict input checks passed for all nine cases.')


if __name__ == '__main__':
    verify_inputs()
