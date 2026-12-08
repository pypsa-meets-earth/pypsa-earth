"""Isolated 2030 reproduction/pilots; reuse the existing solver and prepared B2.

Use the existing PyPSA-Earth environment. Legacy outputs stay in place.
"""
import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
REV = 'nigeria_2030_revision_20261207'
OUT = ROOT / 'analysis' / REV
DATA = ROOT / 'data' / REV
NAME = 'elec_s_10_ec_lcopt_1h.nc'
PREP = ROOT / 'networks/nigeria_final_v1_B2' / NAME
ARCHIVE = Path(os.environ.get('NIGERIA_LEGACY_METRICS', ROOT / 'analysis/output/nigeria_final_v1/metrics.csv'))
os.environ.setdefault('MPLCONFIGDIR', str(OUT / 'cache'))
os.environ.setdefault('XDG_CACHE_HOME', str(OUT / 'cache'))
sys.path.insert(0, str(ROOT / 'analysis'))
import numpy as np
import pandas as pd
import pypsa
import yaml
from nigeria_results import extract_metrics
from process_cost_data import load_costs


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save(p, value):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(value, indent=2, default=str) + '\n')


def initialize():
    manifest = OUT / 'protected_manifest.json'
    if manifest.exists():
        raise FileExistsError(manifest)
    OUT.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    archived = pd.read_csv(ARCHIVE)
    assert len(archived) == 31 and archived.scenario.is_unique
    paths = [ARCHIVE, PREP, ROOT/'config.default.yaml']
    for code in archived.scenario:
        paths.extend([ROOT/f'configs/nigeria_final_v1/{code}.yaml', ROOT/f'results/nigeria_final_v1_{code}/networks/{NAME}'])
    paths.extend(ROOT.glob('scripts/*.py'))
    paths.extend(ROOT.glob('data/nigeria_study/final_v1/*'))
    paths.extend(ROOT.glob('resources/nigeria_final_v1_B2/**/*'))
    # Also protect the user's modified/untracked analysis files present at start.
    status = subprocess.check_output(['git','status','--porcelain','-uall'], cwd=ROOT, text=True)
    for line in status.splitlines():
        p = ROOT / line[3:]
        if REV not in str(p) and p.is_file():
            paths.append(p)
    record = {str(p): sha(p) for p in paths if p.is_file() and p != Path(__file__)}
    for row in archived.itertuples():
        p = ROOT/f'results/nigeria_final_v1_{row.scenario}/networks/{NAME}'
        assert record[str(p)] == row.network_sha256, f'Archive fingerprint mismatch: {p}'
    save(manifest, record)
    (OUT/'initial_git_status.txt').write_text(status)
    save(OUT/'provenance.json', {'branch': subprocess.check_output(['git','branch','--show-current'],text=True).strip(),
        'commit': subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),
        'python':sys.version,'pypsa':pypsa.__version__,'prepared_input':str(PREP),
        'scope':'2030 only; pilots are not an approved reference',
        'tolerances':{'objective_relative':1e-5,'energy_emissions_relative':1e-5,'capacity_gw_absolute':.001,'balance_mw':.001,'unserved_mwh':1e-6}})
    shutil.copyfile(ARCHIVE, OUT/'archived_metrics.csv')
    print('Protected',len(record),'files; all 31 network hashes match archived metrics.')


def verify():
    record = json.loads((OUT/'protected_manifest.json').read_text())
    changed = [p for p,h in record.items() if not Path(p).is_file() or sha(p)!=h]
    save(OUT/'preservation_check.json', {'files_checked':len(record),'changed':changed})
    if changed:
        raise ValueError(changed)
    print('All protected files unchanged:',len(record))


def configuration(case, source):
    c = copy.deepcopy(source)
    c.pop('solver_result',None)
    c['run']['name'] = REV+'_'+case
    c['nigeria_study']['scenario'] = case
    c['nigeria_study']['group'] = '2030_revision_pilot'
    c['revision_pilot'] = {'model_year':2030,'weather_year':2024,'source_prepared':str(PREP.relative_to(ROOT)),
                           'status':'legacy reproduction' if case=='B2_reproduction' else 'unapproved assumption sensitivity'}
    return c


def costs(c):
    return load_costs(ROOT/c['costs']['input_file'],c['costs'],c['electricity']['max_hours'],1.)


def prepare(case):
    n = pypsa.Network(PREP)
    c = configuration(case,n.meta)
    oldcost = costs(c)
    if case.startswith('L07'):
        for group in ['renewable','battery']:
            c['costs']['discountrate_groups'][group]['rate'] = 1.07/1.02-1
        c['nigeria_study'].update(nominal_renewable_wacc=.07,nominal_battery_wacc=.07)
    if 'cap30' in case:
        reference=json.loads((OUT/'B2_reproduction_metrics.json').read_text())
        cap=.70*reference['emissions_mt']*1e6
        c['co2']['limit']=cap
        c['nigeria_study']['co2_cap_basis']='30% reduction from reproduced uncapped B2; shared pilot budget, not an NDC target'
        c['revision_pilot']['frozen_cap_tco2']=cap
        n.add('GlobalConstraint','CO2Limit',type='primary_energy',carrier_attribute='co2_emissions',sense='<=',constant=cap)
    if 'battery1468' in case:
        c['costs']['discountrate_groups']['battery']['rate']=1.1468/1.02-1
        c['nigeria_study']['nominal_battery_wacc']=.1468
    if 'gas85' in case:
        c['nigeria_study']['new_gas_availability'] = .85
        ids=n.generators.index[n.generators.carrier.isin(['CCGT','OCGT']) & n.generators.p_nom_extendable]
        n.generators.loc[ids,'p_max_pu']=.85
        for name in ids.intersection(n.generators_t.p_max_pu.columns):
            n.generators_t.p_max_pu[name]=.85
    if 'capex1450' in case:
        # Preserve annual monetary FOM: changing investment alone would change FOM.
        raw=pd.read_csv(ROOT/c['costs']['input_file'])
        hit=(raw.technology=='CCGT') & (raw.parameter=='investment')
        original=float(raw.loc[hit,'value'].iloc[0])
        raw.loc[hit,'value']=original*1450/2100
        fom=(raw.technology=='CCGT') & (raw.parameter=='FOM')
        raw.loc[fom,'value']=raw.loc[fom,'value'].astype(float)*2100/1450
        p=DATA/f'costs_{case}.csv'
        if p.exists(): raise FileExistsError(p)
        raw.to_csv(p,index=False)
        c['costs']['input_file']=str(p.relative_to(ROOT))
        c['nigeria_study']['cost_source_sha256']=sha(p)
        c['revision_pilot']['capex_test']='CCGT 1450/2100 times legacy real CAPEX; annual monetary FOM held fixed'
    if case != 'B2_reproduction':
        newcost=costs(c)
        for tech in ['solar','onwind','CCGT','OCGT']:
            ids=n.generators.index[n.generators.carrier.eq(tech)]
            assert np.allclose(n.generators.loc[ids,'capital_cost'],oldcost.at[tech,'capital_cost'])
            n.generators.loc[ids,'capital_cost']=newcost.at[tech,'capital_cost']
        ids=n.storage_units.index[n.storage_units.carrier.eq('battery')]
        assert np.allclose(n.storage_units.loc[ids,'capital_cost'],oldcost.at['battery','capital_cost'])
        n.storage_units.loc[ids,'capital_cost']=newcost.at['battery','capital_cost']
    n.meta=c
    dest=ROOT/'networks'/c['run']['name']/NAME
    config=ROOT/'configs'/REV/f'{case}.yaml'
    if dest.exists() or config.exists(): raise FileExistsError(case)
    dest.parent.mkdir(parents=True,exist_ok=True)
    config.parent.mkdir(parents=True,exist_ok=True)
    config.write_text(yaml.safe_dump(c,sort_keys=False))
    if case=='B2_reproduction':
        shutil.copyfile(PREP,dest)
    else:
        n.export_to_netcdf(dest)
    save(OUT/f'{case}_inputs.json', {'config':str(config.relative_to(ROOT)),'config_sha256':sha(config),
         'prepared':str(dest.relative_to(ROOT)),'prepared_sha256':sha(dest),'source_sha256':sha(PREP),
         'cost_source_sha256':sha(ROOT/c['costs']['input_file']),'solver':c['solving'],
         'changes':c['revision_pilot']})


def solve(case):
    import solve_network as solver
    configpath=ROOT/'configs'/REV/f'{case}.yaml'
    c=yaml.safe_load(configpath.read_text())
    run=c['run']['name']
    dest=ROOT/'results'/run/'networks'/NAME
    if dest.exists(): raise FileExistsError(dest)
    log=ROOT/'logs'/run
    log.mkdir(parents=True,exist_ok=True)
    dest.parent.mkdir(parents=True,exist_ok=True)
    n=pypsa.Network(ROOT/'networks'/run/NAME)
    n.meta=c
    solver.opts=['1h']
    solver.snakemake=SimpleNamespace(config=c,params=SimpleNamespace(policy_config=c['policy_config']))
    n=solver.prepare_network(n,c['solving']['options'],c['solving']['options'])
    # Keep Gurobi's incidental default logfile out of the repository root.
    cwd=Path.cwd()
    os.chdir(log)
    try:
        n=solver.solve_network(n,c,c['solving'],log_fn=str(log/'solver.log'))
    finally:
        os.chdir(cwd)
    n.export_to_netcdf(dest)
    metrics=extract_metrics(n)
    metrics.update(run_id=run,network_sha256=sha(dest),model_year=2030,weather_year=2024)
    save(OUT/f'{case}_metrics.json',metrics)
    print(json.dumps({k:metrics[k] for k in ['objective_usd','new_solar_gw','new_CCGT_gw','emissions_mt','unserved_twh']}))


def compare():
    current=json.loads((OUT/'B2_reproduction_metrics.json').read_text())
    archive=pd.read_csv(ARCHIVE).set_index('scenario').loc['B2']
    rows=[]
    for key in archive.index:
        if key not in current or not isinstance(current[key],(int,float)) or pd.isna(archive[key]):continue
        value=float(archive[key]); actual=current[key]
        if not np.isfinite(actual):continue
        tol=.001 if key.endswith('_gw') or key.endswith('_gwh') else max(1e-7,abs(value)*1e-5)
        if key in ['objective_residual_usd','power_balance_residual_mw']:tol=1. if key.endswith('_usd') else .001
        rows.append({'metric':key,'archived':value,'reproduced':actual,'difference':actual-value,'tolerance':tol,'passed':abs(actual-value)<=tol})
    df=pd.DataFrame(rows); df.to_csv(OUT/'B2_reproduction_comparison.csv',index=False)
    save(OUT/'reproduction_gate.json',{'passed':bool(df.passed.all()),'failed_metrics':df.loc[~df.passed,'metric'].tolist()})
    if not df.passed.all():raise ValueError(df.loc[~df.passed].to_string(index=False))
    print('B2 reproduction passed',len(df),'archived metric comparisons')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['initialize','verify','prepare','solve','compare'])
    parser.add_argument('--case',default='B2_reproduction',choices=['B2_reproduction','B2_gas85','B2_capex1450','L07_reference','L07_gas85','L07_capex1450','B2_cap30','B2_cap30_gas85','B2_cap30_battery1468'])
    args=parser.parse_args()
    if args.action in ['prepare','solve']:
        if args.case!='B2_reproduction':
            assert json.loads((OUT/'reproduction_gate.json').read_text())['passed']
        globals()[args.action](args.case)
    else:globals()[args.action]()
