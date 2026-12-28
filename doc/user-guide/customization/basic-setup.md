<!--
SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors

SPDX-License-Identifier: CC-BY-4.0
-->

# Basic Setup

A good starting point to customize your model are settings of the default configuration file `config.default.yaml`. You may want to do a reserve copy of your current configuration file and then overwrite it by a default configuration:

```bash
cp config.default.yaml config.yaml
```

## Specify the country/region of interest

The model can be adapted to include any country, multiple countries (e.g. `Nigeria` and `Benin`) or full continents (currently whole regions, such as `Africa`, `Asia`, `Europe`, `Oceania`, `NorthAmerica`, and `SouthAmerica`, are available for simulation) using `countries` argument:

```yaml
countries: ["NG", "BJ"]
```

The PyPSA meets Earth initiative also supports dedicated regional models:

| Countries | Regional model |
|---|---|
| BN, KH, ID, LA, MY, MM, PH, SG, TH, TL, VN | [PyPSA-ASEAN](https://github.com/pypsa-meets-earth/pypsa-asean) |
| US | [PyPSA-NorthAmerica](https://github.com/pypsa-meets-earth/pypsa-northamerica) |

These community-maintained models are soft forks of PyPSA-Earth. Users are encouraged to test and contribute to them, and developers of other regional soft forks are welcome to have their models listed here.

## Configure `enable` section to download/build data

For a successful model run, ensure the download of essential open-source data, including databundle and cost data, is activated in the `enable` section:

```yaml
enable:
retrieve_databundle: true  #  Recommended 'true', for the first run. Otherwise data might be missing.
retrieve_cost_data: true  # true: retrieves cost data from technology data and saves in resources/costs.csv, false: uses cost data in data/costs.csv
download_osm_data: true  # If 'true', OpenStreetMap data will be downloaded for the above given countries
build_natura_raster: false # If True, than an exclusion raster will be build
build_cutout: false
# If "build_cutout" : true, then environmental data is extracted according to `snapshots` date range and `countries`
```

After the initial run, it is recommended to set the retrieval of databundle and cost data to `false` to prevent unnecessary redownloading of data.

When `build_natura_raster: false` is utilized, the exclusion raster for protected areas is sourced from the pre-compiled `data/natura.tiff` file downloaded with the databundle. Conversely, if `build_natura_raster` is set to true, the exclusion raster, delineating areas where renewables cannot be installed, is computed using the `build_natura_raster rule`.

For a region with an available pre-built 2013 cutout, use `retrieve_cutout: true` and `build_cutout: false`.
When no suitable pre-built or local cutout is available, set `retrieve_cutout: false` and `build_cutout: true` to generate a custom cutout. However, it is essential to first configure the `Copernicus Climate Data Store (CDS) API`. Detailed instructions for setting up the `Copernicus API` can be found in [customization_copernicus](copernicus-data.md).
After successfully building a cutout, disable both `build_cutout` and `retrieve_cutout` to reuse it.

!!! note
    No CDS API credentials are required when retrieving or reusing an existing cutout.

!!! tip
    Additionally, if you encounter issues with failed `retrieve_databundle`, you can use the following script to debug it through the command line interface (CLI):

    ```bash
    python scripts/non_workflow/databundle_cli.py
    ```

## Specify the weather year scope

Likewise, the example's temporal scope can be restricted (e.g. to 7 days):

```yaml
snapshots:
  start: "2013-03-01"
  end: "2013-03-07"
  inclusive: "left" # end is not inclusive
```

Ensure that the selected date range aligns with the dates available in the cutout dataset. If the weather data within the cutouts corresponds to the year 2013, then the range of snapshots should fall within that same year.

## Specify the demand year

By default, the demand weather year is inferred from `snapshots.start`:

```yaml
load_options:
  source: "gegis"
  weather_year: derive_from_snapshots
  prediction_year: 2030
  scale: 1
```

For GEGIS, `weather_year` selects the weather conditions used to generate the demand profile, while `prediction_year` selects the socioeconomic scenario year. Supported weather years are 2011, 2013, and 2018. DemandCast provides demand years from 2000 to 2025 (2025 is available for 91 countries) and does not use `prediction_year`.

An explicit integer, such as `weather_year: 2013`, selects the demand year independently of snapshots and cutout selection. The configured snapshot range is never changed.

Demand is aligned to snapshots by month, day, and hour. Weekdays are not preserved when the years differ. If the demand year has no February 29, its February 28 profile is reused for February 29. Missing required timestamps or demand values raise an error.

When deriving a year from snapshots, the range must remain within one calendar year. January 1 of the following year is accepted as an exclusive end boundary.

## Use custom demand data

To use custom GEGIS demand profiles, set `load_options.weather_year` to a custom identifier ending in `_custom`, for example `2013_custom`. For Nigeria with `prediction_year: 2030`, place `Africa.csv` or `Africa.nc` in `data/ssp2-2.6/2030/era5_2013_custom/`.

The CSV must follow the bundled format, with semicolon-separated `region_code`, `time`, `region_name` and `Electricity demand` columns. The custom identifier selects a folder rather than a calendar year: timestamps are used directly and must cover the configured snapshots.

## Configure `atlite` section

PyPSA-Earth processes historical weather data using [atlite](https://atlite.readthedocs.io/en/latest/). The selected cutout must cover the snapshot dates.

Use a cutout name template containing `{year}` as both the default name and its definition key:

```yaml
snapshots:
  start: "2018-01-01"
  end: "2019-01-01"
  inclusive: "left"

load_options:
  weather_year: derive_from_snapshots

atlite:
  nprocesses: 4
  default: "cutout-{year}-era5"
  cutouts:
    "cutout-{year}-era5":
      module: era5
      dx: 0.3
      dy: 0.3
```

This selects `cutout-2018-era5.nc`. Specify the template without the `.nc` extension. Tutorial runs append `-tutorial`. Automatic cutout naming uses the snapshot year independently of an explicitly selected demand year. The planning horizon remains unchanged.

For a custom cutout, specify its name and definition explicitly:

```yaml
atlite:
  default: my_fancy_cutout
  cutouts:
    my_fancy_cutout:
      module: era5
      dx: 0.1
      dy: 0.1
      x: [130, 145]
      y: [30, 45]
```

An explicit cutout name and parameter definition can be used for custom cutouts, including an optional `time` range. Renewable technologies with `cutout: auto` use the resolved `atlite.default`, while explicit technology-specific cutout names remain unchanged.

Enable `retrieve_cutout` to download an available pre-built cutout. The retrieval rule selects a bundle matching the requested cutout name, tutorial mode and all selected countries. If several bundles match, it chooses the smallest geographic coverage. To build locally, disable `retrieve_cutout` and enable `build_cutout`. Choosing to build a cutout that is also available for retrieval produces an informational log message. For an existing local cutout, both options can be disabled.

Demand data must cover the configured snapshots after any calendar alignment, while the weather dataset used to build the cutout must independently cover the actual snapshot dates. Both demand and cutout datasets are assumed to provide hourly data, consistent with the resolution of ERA5 reanalysis data.

To explore additional settings, refer to the [configuration](../configuration.md) page.
