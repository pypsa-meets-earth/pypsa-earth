"""Rebuild a legacy prepared-network template in a fresh namespace, without solving."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

import yaml

ROOT = Path(__file__).resolve().parents[1]
PROFILES = {
    'expansion': ('nigeria_final_v1_B2','configs/nigeria_final_v1/B2.yaml','copt','2030'),
    'historical': ('nigeria_2024_validation','configs/config.nigeria.2024.yaml','v1.0','2025'),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('template',choices=PROFILES)
    parser.add_argument('tag',help='New cache tag, using letters and digits')
    parser.add_argument('--from-physical-cache',action='store_true',
                        help='Rebuild electricity and clustered stages from cached base, profiles and shapes')
    parser.add_argument('--dry-run',action='store_true')
    args = parser.parse_args()
    if not args.tag.isascii() or not args.tag.isalnum():
        parser.error('The cache tag must contain only ASCII letters and digits')
    os.chdir(ROOT)
    old,config_path,ll,year = PROFILES[args.template]
    run = f'nigeria_cache_rebuild_{args.template}_{args.tag}'
    paths = [Path(area)/run for area in ['networks','resources','logs','benchmarks']]
    if any(p.exists() or p.is_symlink() for p in paths):
        raise FileExistsError(f'Pick a new cache tag. {run} already exists.')
    cfg = yaml.safe_load(Path(config_path).read_text())
    cfg['run']['name'] = run
    # Historical technology data are available locally from the archived run.
    cfg['enable']['retrieve_cost_data'] = False
    if args.template == 'historical':
        cfg['costs']['input_file'] = f'resources/{old}/costs_{year}.csv'
    folder = Path('networks')/run
    folder.mkdir(parents=True)
    config = folder/'rebuild.yaml'
    config.write_text(yaml.safe_dump(cfg,sort_keys=False))
    entries = []
    allowed = ['prepare_network']
    if args.from_physical_cache:
        allowed += ['process_cost_data','add_electricity','simplify_network','cluster_network','add_extra_components']
        entries += [('networks','base.nc'),('resources','powerplants.csv'),('resources','demand_profiles.csv')]
        entries += [('resources',f'bus_regions/regions_{suffix}.geojson') for suffix in ['onshore','offshore']]
        source_resources = Path('resources')/old
        for directory in ['shapes','renewable_profiles']:
            entries += [('resources',str(p.relative_to(source_resources)))
                        for p in sorted((source_resources/directory).rglob('*')) if p.is_file()]
    else:
        entries += [('networks','elec_s_10_ec.nc'),('resources',f'costs_{year}_elec.csv')]
    for area,relative in entries:
        src = ROOT/area/old/relative
        if not src.is_file():
            raise FileNotFoundError(src)
        dest = Path(area)/run/relative
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.symlink_to(src.resolve())
    target = folder/f'elec_s_10_ec_l{ll}_1h.nc'
    command = [sys.executable,'scripts/run_nigeria_model.py','--snakemake','-s','Snakefile',
               '--cores','4',str(target),'--configfile',str(config),'--printshellcmds',
               '--allowed-rules',*allowed]
    if args.dry_run:
        command.append('--dry-run')
    env = {**os.environ,'MPLCONFIGDIR':str(ROOT/'.snakemake/cache'),
           'XDG_CACHE_HOME':str(ROOT/'.snakemake/cache'),
           'XDG_DATA_HOME':str(ROOT/'.snakemake/data')}
    print(shlex.join(command),flush=True)
    with (folder/'rebuild.log').open('w') as log:
        print(shlex.join(command),file=log,flush=True)
        run_process = subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,env=env)
    if run_process.returncode:
        print((folder/'rebuild.log').read_text())
        raise SystemExit(run_process.returncode)
    print(str(folder/'rebuild.log'))
    if not args.dry_run:
        print(f'New cache available for review at {target}')


if __name__ == '__main__':
    main()
