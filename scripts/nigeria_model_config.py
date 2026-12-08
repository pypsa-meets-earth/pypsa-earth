"""Resolve the editable study YAML into independent Snakemake cases."""
import re
from pathlib import Path

STUDY_CONFIG = Path('configs/nigeria_model/study.yaml')
NAME = re.compile(r'[a-z][a-z0-9_]*')


def merge(base, overrides):
    result = dict(base)
    for key, value in overrides.items():
        previous = result.get(key)
        result[key] = merge(previous, value) if isinstance(value, dict) and isinstance(previous, dict) else value
    return result


def resolve_cases(config):
    cases = {}
    for group in config['matrix']:
        budget_key = group.get('budget')
        for year in group['years']:
            for name in group['scenarios']:
                assert NAME.fullmatch(name) and (budget_key is None or NAME.fullmatch(budget_key))
                key = f'{year}_{name}' + (f'_{budget_key}' if budget_key else '')
                if key in cases:
                    raise ValueError(f'Duplicate configured case {key}')
                horizon = config['years'][year]
                settings = merge(config['reference'], config['scenarios'][name])
                budget = config['emissions_budgets'][budget_key] if budget_key else None
                historical = horizon.get('historical', False)
                if budget:
                    absolute = 'absolute_tco2' in budget
                    if historical or absolute == ('fraction' in budget):
                        raise ValueError(f'Invalid emissions budget for {key}')
                    if absolute and budget['absolute_tco2'] <= 0:
                        raise ValueError(f'Nonpositive cap for {key}')
                    if not absolute and not 0 < budget['fraction'] <= 1:
                        raise ValueError(f'Invalid cap fraction for {key}')
                paths = config['inputs']
                physical = paths['historical_network' if historical else 'expansion_network']
                inputs = {'physical':physical, 'fleet':paths['fleet'], 'raw_cost_anchor':paths['costs']}
                if historical:
                    inputs.update(historical_observations=paths['historical_observations'],
                                  expansion_template=paths['expansion_network'])
                projected = year > settings['capex_anchor_year'] and not settings.get('constant_capex', False) and not historical
                if projected:
                    inputs['projections'] = paths['projections']
                ref = None if not budget or 'absolute_tco2' in budget else f"{year}_{budget['reference']}"
                cases[key] = {'id':key, 'model_year':year, 'scenario':name, 'historical':historical,
                              'horizon':horizon, 'settings':settings, 'budget':budget,
                              'cap_reference':ref, 'projected':projected, 'inputs':inputs}
    for key,case in cases.items():
        if case['cap_reference'] and case['cap_reference'] not in cases:
            raise ValueError(f"{key} requires {case['cap_reference']} in the matrix")
    return cases


def output_root(config):
    root = Path(config['output_root'])
    # Keep all current and future execution outputs outside the legacy trees.
    if (len(root.parts) != 2 or root.parts[0] != 'results'
            or not re.fullmatch(r'nigeria_authoritative_[a-zA-Z0-9_]+',root.name)
            or root.resolve().parent != Path('results').resolve()
            or root.is_symlink()):
        raise ValueError('output_root must be results/nigeria_authoritative_<version>, without symlinks')
    return root
