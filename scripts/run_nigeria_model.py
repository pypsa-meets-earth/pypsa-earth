"""Launch the Nigeria Snakemake workflow and retain the command transcript."""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys
from datetime import datetime, timezone

import yaml

from nigeria_model_config import STUDY_CONFIG, output_root

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target',help='Case ID, all, report, or reproduce_all')
    parser.add_argument('--cores',type=int,default=4)
    parser.add_argument('--dry-run',action='store_true')
    parser.add_argument('--reproduce',action='store_true',help='Compare a case against the frozen preliminary result')
    parser.add_argument('--study',type=Path,default=STUDY_CONFIG)
    args = parser.parse_args()
    os.chdir(ROOT)
    cfg = yaml.safe_load(args.study.read_text())
    output = output_root(cfg)
    output.mkdir(parents=True,exist_ok=True)
    if args.target in {'all','reproduce_all'}:
        target = args.target
    elif args.target == 'report':
        target = str(output/'report/complete.json')
    elif args.target.replace('_','').isalnum():
        target = str(output/'cases'/args.target/('reproduction.json' if args.reproduce else 'manifest.json'))
    else:
        parser.error('Invalid case ID')
    command = [sys.executable,str(Path(__file__).absolute()),'--snakemake',
               '-s','Snakefile.nigeria','--cores',str(args.cores),target,
               '--configfile',str(args.study),'--printshellcmds','--rerun-incomplete']
    if args.dry_run:
        command.append('--dry-run')
    if args.target == 'report':
        command.extend(['--forcerun','report'])
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S.%fZ')
    log = output/'commands'/f'{stamp}_{args.target}.log'
    log.parent.mkdir(parents=True,exist_ok=True)
    cache = str(ROOT/'.snakemake/cache')
    env = {**os.environ,'MPLCONFIGDIR':cache,'XDG_CACHE_HOME':cache}
    with log.open('w') as transcript:
        print(shlex.join(command),file=transcript,flush=True)
        with subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=env) as process:
            for line in process.stdout:
                transcript.write(line)
                print(line,end='',flush=True)
            status = process.wait()
        print(f'Exit code: {status}',file=transcript)
    return status


if __name__ == '__main__':
    if sys.argv[1:2] == ['--snakemake']:
        # Snakemake 7 uses appdirs on macOS, which ignores XDG_CACHE_HOME.
        # Keep its cache in the repository where the workflow has write access.
        from snakemake import main as snakemake_main
        from snakemake import common
        class WorkspaceCache(type(common.get_appdirs())):
            @property
            def user_cache_dir(self):
                return str(ROOT/'.snakemake/cache')

        common.APPDIRS = WorkspaceCache('snakemake','snakemake')
        del sys.argv[1]
        snakemake_main()
    else:
        sys.exit(main())
