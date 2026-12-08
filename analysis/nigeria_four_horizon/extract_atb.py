"""Extract the ATB 2025 CAPEX trajectories and verify the published storage cost equation."""
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[2]/'data/nigeria_four_horizon'
candidate = pd.read_csv(DATA/'atb_capex_candidates.csv')
data = candidate[candidate.core_metric_case.eq('R&D')].rename(
    columns={'core_metric_variable':'year','value':'atb_capex'})
assert data.scenario.eq('Moderate').all() and data.atb_year.eq(2025).all()
rows = []
for tech,source,detail in [('solar','UtilityPV','Class5'),('onwind','LandbasedWind','Class7')]:
    subset = data[data.technology.eq(source)&data.techdetail.eq(detail)]
    for year, group in subset.groupby('year'):
        assert group.atb_capex.nunique()==1
        rows.append({'technology':tech,'year':year,'atb_capex':group.atb_capex.iloc[0],
                     'source_technology':source,'source_config':detail,'units':'USD/kW'})
battery = data[data.technology.eq('Utility-Scale Battery Storage')].copy()
battery['duration'] = battery.techdetail.str.extract(r'^(\d+)')[0].astype(int)
for year, group in battery.groupby('year'):
    assert group.groupby('duration').atb_capex.nunique().eq(1).all()
    capex = group.groupby('duration').atb_capex.first()
    assert list(capex.index)==[2,4,6,8,10]
    energy = (capex.at[10]-capex.at[2])/8
    power = capex.at[2]-2*energy
    np.testing.assert_allclose(power+capex.index*energy,capex,rtol=0,atol=1e-8)
    for tech,value,units in [('battery storage',energy,'USD/kWh'),('battery inverter',power,'USD/kW')]:
        rows.append({'technology':tech,'year':year,'atb_capex':value,
                     'source_technology':'Utility-Scale Battery Storage',
                     'source_config':'Linear fit across 2, 4, 6, 8 and 10 hours','units':units})
out = pd.DataFrame(rows).sort_values(['technology','year'])
out['ratio'] = out.atb_capex/out.technology.map(out[out.year.eq(2030)].set_index('technology').atb_capex)
assert out.groupby('technology').year.nunique().eq(4).all()
out.to_csv(DATA/'technology_cost_components.csv',index=False)
