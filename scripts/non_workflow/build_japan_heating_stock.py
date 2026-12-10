# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Reconstruct Japan's FY2023 heating technology stock (issue #70).

Steps
-----
1. Load source extracts (shipments, household survey, energy by end use).
2. Units in use: from the MOE household survey where available, otherwise
   reconstructed from annual shipments with a survival curve.
3. Convert unit counts to rated thermal output and input capacity.
4. Map technologies to model carriers (kerosene and LPG -> oil).
5. Distribute survey-covered technologies over regions and city classes.
6. Estimate residential final energy and useful heat by fuel and end use.
7. Write ``heating_stock_2023.csv`` and ``heat_production_2023.csv`` and
   compare with model capacities on the input and output side.

Usage
-----
    python scripts/non_workflow/build_japan_heating_stock.py
    python scripts/non_workflow/build_japan_heating_stock.py --sources-only

``--sources-only`` parses the source files and writes the extracts to
``data/japan_heating_stock/raw/`` without building the stock.

Requirements
------------
- ``pdftotext`` (poppler-utils) on the PATH.
- Source files saved under ``data/japan_heating_stock/raw/`` with the file
  names in ``HPTCJ_EDITIONS`` and ``MOE_TABLES`` (see the README there).
"""

import re
import subprocess
import sys
from math import gamma
from pathlib import Path

import numpy as np
import pandas as pd

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "japan_heating_stock"
RAW_DIR = DATA_DIR / "raw"
REFERENCE_YEAR = 2023
KWH_PER_MCAL = 1.163

# --- HPTCJ Data Book -------------------------------------------------------

# Editions: edition -> local file name in RAW_DIR.
# Download from https://www.hptcj.or.jp/download/data_book/
# (2024 edition: https://www.hptcj.or.jp/download/assets/pdf/DataBook_2024.pdf,
#  2025 edition: https://www.hptcj.or.jp/download/assets/datebook2025.pdf)
HPTCJ_EDITIONS = {
    "2024": "hptcj_databook_2024.pdf",
    "2025": "hptcj_databook_2025.pdf",
}

# Shipment tables: PDF page -> (section, sector, multiplier to units)
HPTCJ_SHIPMENT_PAGES = {
    14: ("9", "residential", 1000),  # room AC, thousand units
    15: ("10", "residential", 1),  # heating appliances
    16: ("11", "residential", 1),  # water heaters
    17: ("12", "services_industry", 1),  # refrigeration and AC
    18: ("13", "services_industry", 1),  # commercial water heaters
}

# Residential energy per household by end use and fuel (section 7). The
# 2024 edition reports FY2023.
HPTCJ_END_USE = {"edition": "2024", "page": 12, "section": "7"}
HPTCJ_END_USE_FUELS = [
    "electricity",
    "solar",
    "coal etc.",
    "city gas",
    "LPG",
    "kerosene",
]
HPTCJ_END_USES = {"暖房": "space", "給湯": "water"}

# HPTCJ row labels -> English technology names
HPTCJ_TECHNOLOGIES = {
    "ルームエアコン": "room air conditioner",
    "エアコン": "room air conditioner",
    "ガス温水給湯暖房機": "gas hot-water heating unit",
    "石油ストーブ": "kerosene stove",
    "石油温風暖房機": "kerosene fan heater",
    "電気温水器": "electric water heater",
    "ガス湯沸器": "gas water heater",
    "ガス風呂がま": "gas bath boiler",
    "石油給湯器": "kerosene water heater",
    "太陽熱温水器": "solar water heater",
    "家庭用ヒートポンプ給湯機": "heat pump water heater (EcoCute)",
    "パッケージエアコン": "packaged air conditioner",
    "氷蓄熱パッケージエアコン": "ice-storage packaged air conditioner",
    "チリングユニット": "chilling unit",
    "ガスエンジンヒートポンプエアコン": "gas engine heat pump air conditioner",
    "吸収式冷凍機": "absorption chiller",
    "ターボ冷凍機": "turbo chiller",
    "業務用ヒートポンプ給湯機": "commercial heat pump water heater",
}
# Labels printed over two lines; the number row follows the first part.
HPTCJ_LABEL_ALIASES = {"ガスエンジン": "ガスエンジンヒートポンプエアコン"}

_NUMBER = r"(?:\d{1,3}(?:,\d{3})+|\d+|[-ー])"

# --- MOE household CO2 survey ----------------------------------------------

# FY2023 tables (e-Stat, 閲覧用 Excel), all-Japan folder:
# https://www.e-stat.go.jp/stat-search/files?page=1&kikan=00650&toukei=00650408&tstat=000001228745&cycle=8&tclass1=000001228765&layout=datalist
MOE_TABLES = {
    "2-1": "moe_kateico2_fy2023_t2-1.xlsx",  # appliances in use per household
    "2-3": "moe_kateico2_fy2023_t2-3.xlsx",  # year of manufacture (TV, fridge, AC)
    "2-5": "moe_kateico2_fy2023_t2-5.xlsx",  # water heater type
    "3-1": "moe_kateico2_fy2023_t3-1.xlsx",  # heating appliances in use
}
# Tabulation numbers (集計No.) used: national, regions, city classes.
MOE_LEVELS = {"1": "national", "2": "region", "5": "city_class"}
MOE_AREAS = {
    "全国": "JP",
    "北海道": "JP Hokkaido",
    "東北": "JP Tohoku",
    "関東甲信": "JP Kanto-Koshin",
    "北陸": "JP Hokuriku",
    "東海": "JP Tokai",
    "近畿": "JP Kinki",
    "中国": "JP Chugoku",
    "四国": "JP Shikoku",
    "九州": "JP Kyushu",
    "沖縄": "JP Okinawa",
    "都市階級1": "JP city class 1",
    "都市階級2": "JP city class 2",
    "都市階級3": "JP city class 3",
}
MOE_WEIGHT_COLUMN = 4  # households per 100,000 (抽出率調整)
MOE_LABEL_COLUMNS = {"national": 1, "region": 2, "city_class": 2}

# Units in use from the MOE survey: technology -> (table, item, category, kind).
# kind "avg": units per household; "share": % of households (one unit each).
# Technologies sharing an item are split by their reconstructed stock.
SURVEY_STOCK = {
    "heat pump water heater (EcoCute)": (
        "2-5",
        "給湯器・給湯システムの種類",
        "電気ヒートポンプ式給湯器（エコキュート、ネオキュート）",
        "share",
    ),
    "electric water heater": (
        "2-5",
        "給湯器・給湯システムの種類",
        "電気温水器",
        "share",
    ),
    "kerosene water heater": (
        "2-5",
        "給湯器・給湯システムの種類",
        "灯油給湯器（エコフィールを含む）、灯油風呂がま",
        "share",
    ),
    "kerosene stove": (
        "3-1",
        "個別暖房機器の使用台数＜灯油＞灯油ストーブ類を使用",
        "",
        "avg",
    ),
    "kerosene fan heater": (
        "3-1",
        "個別暖房機器の使用台数＜灯油＞灯油ストーブ類を使用",
        "",
        "avg",
    ),
    "electric stove": (
        "3-1",
        "個別暖房機器の使用台数＜電気＞電気ストーブ類を使用",
        "",
        "avg",
    ),
    "electric carpet or kotatsu": (
        "3-1",
        "個別暖房機器の使用台数＜電気＞電気カーペット・こたつを使用",
        "",
        "avg",
    ),
    "electric storage heater": (
        "3-1",
        "個別暖房機器の使用台数＜電気＞電気蓄熱暖房器を使用",
        "",
        "avg",
    ),
    "gas stove": (
        "3-1",
        "個別暖房機器の使用台数＜ガス＞ガスストーブ類を使用",
        "",
        "avg",
    ),
    "wood stove": (
        "3-1",
        "個別暖房機器の使用台数＜木質系＞木質系燃料を使用するストーブ類を使用",
        "1台",
        "share",
    ),
}
# Survey items used only to distribute a national stock over areas.
SURVEY_DISTRIBUTION = {
    "room air conditioner": ("2-1", "エアコン", "", "avg"),
}
# Heating sized for one person rather than a room; reported, not compared.
PERSONAL_HEATING = {"electric carpet or kotatsu"}
# Instantaneous water heaters are rated for peak tap flow, not for average
# heat demand; their rated capacity is not comparable with model capacities.
INSTANTANEOUS = {"gas water heater", "gas bath boiler", "kerosene water heater"}
# Gas appliances: share of city gas by end use; the rest is LPG (model: oil).
GAS_SPLIT_KEY = {"space": "gas (residential space)", "water": "gas (residential water)"}

# --- Technology mapping ----------------------------------------------------

# Source technology -> (sector, end_use, model_carrier, model_technology).
# model_technology None: no heating role or no model equivalent; kept in the
# dataset for completeness but left out of the model comparison.
TECHNOLOGY_MAP = {
    # Reversible air-to-air units: counted once, as space heating heat pumps.
    "room air conditioner": ("residential", "space", "electricity", "air heat pump"),
    "packaged air conditioner": ("services", "space", "electricity", "air heat pump"),
    # Air-to-water heat pumps for water heating.
    "heat pump water heater (EcoCute)": (
        "residential",
        "water",
        "electricity",
        "air heat pump",
    ),
    "commercial heat pump water heater": (
        "services",
        "water",
        "electricity",
        "air heat pump",
    ),
    "electric water heater": (
        "residential",
        "water",
        "electricity",
        "resistive heater",
    ),
    # METI gas appliance statistics include city gas and LPG appliances;
    # LPG maps to oil in the model, so these are split by fuel.
    "gas hot-water heating unit": ("residential", "space", "gas", "gas boiler"),
    "gas water heater": ("residential", "water", "gas", "gas boiler"),
    "gas bath boiler": ("residential", "water", "gas", "gas boiler"),
    "kerosene stove": ("residential", "space", "oil", "oil boiler"),
    "kerosene fan heater": ("residential", "space", "oil", "oil boiler"),
    "kerosene water heater": ("residential", "water", "oil", "oil boiler"),
    # Residential space heaters with survey data only (MOE table 3-1).
    "electric stove": ("residential", "space", "electricity", "resistive heater"),
    "electric carpet or kotatsu": (
        "residential",
        "space",
        "electricity",
        "resistive heater",
    ),
    "electric storage heater": (
        "residential",
        "space",
        "electricity",
        "resistive heater",
    ),
    "gas stove": ("residential", "space", "gas", "gas boiler"),
    # No model equivalent: gas-driven heat pumps; residential biomass heat is
    # a fixed demand in the model.
    "gas engine heat pump air conditioner": ("services", "space", "gas", None),
    "wood stove": ("residential", "space", "biomass", None),
    # Solar thermal: coordinated with the solar thermal sub-issue.
    "solar water heater": ("residential", "water", "solar thermal", None),
    # Cooling equipment: not counted as heating stock.
    "ice-storage packaged air conditioner": (
        "services",
        "cooling",
        "electricity",
        None,
    ),
    "chilling unit": ("services", "cooling", "electricity", None),
    "absorption chiller": ("services", "cooling", "gas", None),
    "turbo chiller": ("services", "cooling", "electricity", None),
}

# Model heat pumps are typed by location ("air" urban, "ground" rural), not by
# heat source; both are compared with the air-source stock.
COMPARISON_GROUPS = {
    "air heat pump": "heat pump",
    "ground heat pump": "heat pump",
    "gas boiler": "gas boiler",
    "oil boiler": "oil boiler",
    "resistive heater": "resistive heater",
}

STOCK_COLUMNS = [
    "reference_year",
    "geography",
    "geography_level",
    "sector",
    "end_use",
    "technology",
    "model_technology",
    "model_carrier",
    "equipment_count",
    "equipment_count_low",
    "equipment_count_high",
    "input_capacity_mw",
    "input_capacity_low_mw",
    "input_capacity_high_mw",
    "thermal_capacity_mw",
    "thermal_capacity_low_mw",
    "thermal_capacity_high_mw",
    "source_id",
    "estimation_method",
    "coverage_flag",
    "notes",
]
BOUNDS = ("value_num", "low_num", "high_num")


def stock_from_shipments(shipments, mean_lifetime, shape=2.0):
    """
    Units in use in ``REFERENCE_YEAR`` from annual shipments.

    Uses a Weibull survival curve with the given mean lifetime (years).

    Parameters
    ----------
    shipments : pd.Series
        Annual unit shipments indexed by year.
    mean_lifetime : float
        Mean equipment lifetime in years.
    shape : float
        Weibull shape parameter.
    """
    scale = mean_lifetime / gamma(1 + 1 / shape)
    age = REFERENCE_YEAR - shipments.index.to_numpy()
    survival = np.exp(-((np.clip(age, 0, None) / scale) ** shape))
    return float((shipments.to_numpy() * survival).sum())


# --- Source loaders --------------------------------------------------------


def _pdf_page_text(pdf, page):
    """Text of one PDF page with its layout kept (columns stay aligned)."""
    return subprocess.run(
        ["pdftotext", "-layout", "-f", str(page), "-l", str(page), str(pdf), "-"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout


def _hptcj_pdf(edition, raw_dir=RAW_DIR):
    pdf = raw_dir / HPTCJ_EDITIONS[edition]
    if not pdf.exists():
        raise FileNotFoundError(
            f"{pdf} not found. Download the HPTCJ Data Book {edition} "
            "(see HPTCJ_EDITIONS) and save it under that name."
        )
    return pdf


def _parse_hptcj_table(text):
    """
    Parse one HPTCJ shipment page into (label, unit, fiscal_year, value) tuples.

    Tables are blocks of a ``年度`` (fiscal year) header followed by one row per
    technology. Missing values (``-``, ``ー``) are skipped. Chiller rows labelled
    ``（USRT）`` give capacity of the technology in the row above.
    """
    records, years, pending, last = [], None, "", None
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("■"):  # ■ marks the source note
            continue
        if line.startswith("年度"):
            years = [int(y) for y in re.findall(r"\b(19\d\d|20\d\d)\b", line)]
            continue
        if years is None:
            continue
        match = re.match(rf"^(.*?)((?:\s+{_NUMBER})+)\s*$", " " + line)
        values = re.findall(_NUMBER, match.group(2)) if match else []
        if match and len(values) == len(years):
            label = (match.group(1).strip() or pending).replace(" ", "")
            label = HPTCJ_LABEL_ALIASES.get(label, label)
            unit = "units"
            if label == "（USRT）":
                label, unit = last, "USRT"
            if label not in HPTCJ_TECHNOLOGIES:
                raise ValueError(f"Unknown HPTCJ label {label!r} in line {line!r}")
            records += [
                (label, unit, year, int(value.replace(",", "")))
                for year, value in zip(years, values)
                if value not in ("-", "ー")
            ]
            last, pending = label, ""
        elif not re.search(r"\d", line):
            pending += line  # label text without numbers, e.g. first half of a label
    return records


def load_hptcj_shipments(raw_dir=RAW_DIR):
    """
    Annual domestic shipments from the HPTCJ Data Book, sections 9-13.

    Combines all editions in ``HPTCJ_EDITIONS``; where editions overlap the
    newest is kept and revisions are reported. Section 9 (room air
    conditioners, thousand units) duplicates the exact counts in section 10
    and only contributes years section 10 lacks.

    Returns
    -------
    pd.DataFrame
        Long format: source_id, edition, section, pdf_page, sector,
        technology, technology_jp, unit, fiscal_year, value.
    """
    rows = []
    for edition in HPTCJ_EDITIONS:
        pdf = _hptcj_pdf(edition, raw_dir)
        for page, (section, sector, scale) in HPTCJ_SHIPMENT_PAGES.items():
            for label, unit, year, value in _parse_hptcj_table(
                _pdf_page_text(pdf, page)
            ):
                rows.append(
                    dict(
                        edition=edition,
                        section=section,
                        pdf_page=page,
                        sector=sector,
                        technology=HPTCJ_TECHNOLOGIES[label],
                        technology_jp=label,
                        unit=unit,
                        fiscal_year=year,
                        value=value * scale if unit == "units" else value,
                    )
                )
    df = pd.DataFrame(rows)

    room_ac = df.query("section == '10' and technology == 'room air conditioner'")
    s9_extra = df.query("section == '9'").pipe(
        lambda d: d[~d.fiscal_year.isin(room_ac.fiscal_year)]
    )
    df = pd.concat([df.query("section != '9'"), s9_extra])

    key = ["technology", "unit", "fiscal_year"]
    by_edition = df.pivot_table(
        index=key, columns="edition", values="value", aggfunc="first"
    )
    revised = by_edition.dropna()
    revised = revised[revised.nunique(axis=1) > 1]
    if not revised.empty:
        print(f"HPTCJ values revised between editions (newest kept):\n{revised}")

    df = df.sort_values("edition").drop_duplicates(key, keep="last")
    df["source_id"] = "hptcj_db" + df.edition + "_s" + df.section.str.zfill(2)
    columns = [
        "source_id",
        "edition",
        "section",
        "pdf_page",
        "sector",
        "technology",
        "technology_jp",
        "unit",
        "fiscal_year",
        "value",
    ]
    return df.sort_values(["sector", "technology", "unit", "fiscal_year"])[columns]


def load_hptcj_end_use(raw_dir=RAW_DIR):
    """
    Residential energy per household by end use and fuel (HPTCJ section 7).

    Returns
    -------
    pd.DataFrame
        end_use, fuel, mcal_per_household (千kcal/世帯), source_id.
    """
    pdf = _hptcj_pdf(HPTCJ_END_USE["edition"], raw_dir)
    rows = []
    for line in _pdf_page_text(pdf, HPTCJ_END_USE["page"]).splitlines():
        # Chart labels may precede the row label on the same line.
        match = re.search(r"(暖房|給湯)\s*\[千kcal/((?:\s+[\d,]+)+)\s*$", line)
        if not match:
            continue
        values = [float(v.replace(",", "")) for v in match.group(2).split()]
        fuels, total = values[:-1], values[-1]
        if len(fuels) != len(HPTCJ_END_USE_FUELS) or abs(sum(fuels) - total) > 2:
            raise ValueError(f"Unexpected HPTCJ end-use row: {line!r}")
        rows += [
            dict(
                end_use=HPTCJ_END_USES[match.group(1)], fuel=fuel, mcal_per_household=v
            )
            for fuel, v in zip(HPTCJ_END_USE_FUELS, fuels)
        ]
    if len(rows) != 2 * len(HPTCJ_END_USE_FUELS):
        raise ValueError("HPTCJ end-use table not found")
    df = pd.DataFrame(rows)
    df["source_id"] = (
        f"hptcj_db{HPTCJ_END_USE['edition']}_s{HPTCJ_END_USE['section'].zfill(2)}"
    )
    return df


def load_moe_tables(raw_dir=RAW_DIR):
    """
    MOE household CO2 survey tables in ``MOE_TABLES``: national, regional and
    city-class rows.

    Returns
    -------
    pd.DataFrame
        Long format: table, level, area, weight (households per 100,000),
        item (header group), category, measure, value. Measures are e.g.
        ``平均[台/世帯]`` (units per household) and ``世帯数分布[%]`` (share
        of households, sampling-weighted).
    """
    rows = []
    for table, filename in MOE_TABLES.items():
        path = raw_dir / filename
        if not path.exists():
            raise FileNotFoundError(
                f"{path} not found. Download MOE table {table} (see MOE_TABLES)."
            )
        sheet = pd.read_excel(path, header=None).fillna("")
        item = sheet.iloc[5].replace("", np.nan).ffill().fillna("")
        measure = sheet.iloc[7].replace("", np.nan).ffill().fillna("")
        for r in range(10, sheet.shape[0]):
            level = MOE_LEVELS.get(str(sheet.iat[r, 0]).strip())
            if level is None:
                continue
            label = str(sheet.iat[r, MOE_LABEL_COLUMNS[level]]).strip()
            if label not in MOE_AREAS:
                continue
            for column in range(MOE_WEIGHT_COLUMN + 1, sheet.shape[1]):
                value = sheet.iat[r, column]
                if value == "" or isinstance(value, str):
                    continue
                rows.append(
                    dict(
                        table=table,
                        level=level,
                        area=MOE_AREAS[label],
                        weight=float(sheet.iat[r, MOE_WEIGHT_COLUMN]),
                        item=str(item[column]).replace("\n", ""),
                        category=str(sheet.iat[9, column]).strip(),
                        measure=str(measure[column]).replace("\n", ""),
                        value=float(value),
                    )
                )
    return pd.DataFrame(rows)


def load_sources():
    """
    Load all source extracts, keyed by name.

    JRAIA statistics are not public and METI annual series before 2006 are
    not accessible (see ``sources.csv``).
    """
    return {
        "hptcj_shipments": load_hptcj_shipments(),
        "hptcj_end_use": load_hptcj_end_use(),
        "moe_survey": load_moe_tables(),
    }


# --- Stock -----------------------------------------------------------------


def load_assumptions():
    """``assumptions.csv`` with numeric copies of value, low and high."""
    assumptions = pd.read_csv(DATA_DIR / "assumptions.csv")
    for column in ("value", "low", "high"):  # text rows (e.g. methods) become NaN
        assumptions[column + "_num"] = pd.to_numeric(
            assumptions[column], errors="coerce"
        )
    return assumptions


def _assumption(assumptions, technology, parameter):
    row = assumptions.query("technology == @technology and parameter == @parameter")
    if row.empty:
        raise KeyError(f"No assumption {parameter!r} for {technology!r}")
    return row.iloc[0]


def annual_shipments(shipments, technology, first_year=1990, last_year=REFERENCE_YEAR):
    """
    Complete annual shipment series for one technology.

    Missing fiscal years are linearly interpolated. EcoCute starts at zero
    in FY2000 (launched 2001; HPTCJ reports it from FY2005).
    """
    series = (
        shipments.query("technology == @technology and unit == 'units'")
        .set_index("fiscal_year")["value"]
        .astype(float)
    )
    if technology == "heat pump water heater (EcoCute)":
        series[2000] = 0.0
    years = range(max(first_year, series.index.min()), last_year + 1)
    return series.reindex(years).interpolate(method="index")


def survey_per_household(survey, spec, level="national"):
    """
    Units per household for each area of ``level`` from a survey item spec
    ``(table, item, category, kind)``, with each area's household weight.
    """
    table, item, category, kind = spec
    measure = "平均[台/世帯]" if kind == "avg" else "世帯数分布[%]"
    rows = survey.query(
        "table == @table and level == @level and item == @item "
        "and category == @category and measure == @measure"
    ).drop_duplicates("area")
    if rows.empty:
        raise KeyError(f"MOE survey value not found for {spec!r} at {level!r}")
    per_household = rows.set_index("area").value / (100 if kind == "share" else 1)
    return per_household, rows.set_index("area").weight


def build_stock(sources=None):
    """
    Assemble the stock table in the schema of ``STOCK_COLUMNS``.

    National rows: units in use come from the MOE household survey where it
    covers a technology (``SURVEY_STOCK``); otherwise they are reconstructed
    from shipments with a Weibull survival curve (central, low and high
    mean lifetime). Units are multiplied by rated thermal output per unit;
    input capacity is thermal capacity divided by rated efficiency. Gas
    appliances are split into city gas (model gas) and LPG (model oil).

    Regional and city-class rows distribute the national rows of
    technologies with survey data by the survey's units in use per area.
    """
    sources = sources or load_sources()
    shipments = sources["hptcj_shipments"]
    survey = sources["moe_survey"]
    assumptions = load_assumptions()
    shape = _assumption(assumptions, "*", "weibull_shape").value_num
    households = _assumption(assumptions, "*", "households")
    section_ids = shipments.groupby("technology").source_id.agg(
        lambda ids: "; ".join(sorted(set(ids)))
    )

    def reconstructed_units(technology):
        series = annual_shipments(shipments, technology)
        life = _assumption(assumptions, technology, "mean_lifetime")
        units = {b: stock_from_shipments(series, life[b], shape) for b in BOUNDS}
        method = (
            f"Shipments FY{series.index.min()}-{REFERENCE_YEAR} (gaps interpolated), "
            f"Weibull survival (mean {life.value_num:g} y "
            f"[{life.low_num:g}-{life.high_num:g}], shape {shape:g})"
        )
        return units, method

    heating = {
        t: v
        for t, v in TECHNOLOGY_MAP.items()
        if v[1] != "cooling" and v[2] != "solar thermal"
    }
    reconstructed = {
        t: reconstructed_units(t) for t in heating if t in set(shipments.technology)
    }

    rows = []
    for technology, (sector, end_use, carrier, model_tech) in heating.items():
        rating = _assumption(assumptions, technology, "thermal_output_per_unit")
        efficiency = _assumption(assumptions, technology, "rated_efficiency")
        notes = []
        if technology in SURVEY_STOCK:
            spec = SURVEY_STOCK[technology]
            per_household = survey_per_household(survey, spec)[0].iloc[0]
            units = {b: per_household * households[b] * 1e6 for b in BOUNDS}
            # Split items covering several technologies by reconstructed stock.
            group = [t for t, v in SURVEY_STOCK.items() if v[:3] == spec[:3]]
            if len(group) > 1:
                total = sum(reconstructed[t][0]["value_num"] for t in group)
                share = reconstructed[technology][0]["value_num"] / total
                units = {b: u * share for b, u in units.items()}
                notes.append(f"{share:.2f} of MOE item, split by reconstructed stock")
            if technology in reconstructed:
                notes.append(
                    f"reconstructed from shipments: "
                    f"{reconstructed[technology][0]['value_num'] / 1e6:.1f} M units"
                )
            method = (
                f"MOE household CO2 survey FY2023, units in use (table {spec[0]}), "
                f"x households {households.value_num:g} M "
                f"[{households.low_num:g}-{households.high_num:g}]"
            )
            flag, source_id = "survey", f"moe_kateico2_fy2023_t{spec[0]}"
        else:
            units, method = reconstructed[technology]
            flag, source_id = "reconstructed", section_ids[technology]
        method += (
            f"; {rating.value_num:g} kW/unit [{rating.low_num:g}-{rating.high_num:g}]"
            f"; rated efficiency {efficiency.value_num:g} "
            f"[{efficiency.low_num:g}-{efficiency.high_num:g}]"
        )
        thermal = {b: units[b] * rating[b] / 1e3 for b in BOUNDS}
        # Low input: low thermal at high efficiency; high input the reverse.
        inputs = {
            "value_num": thermal["value_num"] / efficiency.value_num,
            "low_num": thermal["low_num"] / efficiency.high_num,
            "high_num": thermal["high_num"] / efficiency.low_num,
        }

        if technology in INSTANTANEOUS:
            flag += "; peak rating, not comparable"
        elif technology in PERSONAL_HEATING:
            flag += "; personal heating, not comparable"
        elif model_tech is None:
            flag += "; no model equivalent"
        base = dict(
            reference_year=REFERENCE_YEAR,
            geography="JP",
            geography_level="national",
            sector=sector,
            end_use=end_use,
            technology=technology,
            model_technology=model_tech,
            model_carrier=carrier,
            source_id=f"{source_id}; assumptions.csv",
            estimation_method=method,
            coverage_flag=flag,
        )

        # Split gas appliances (excluding gas engine heat pumps) by fuel.
        if carrier == "gas" and model_tech is not None:
            share = _assumption(
                assumptions, GAS_SPLIT_KEY[end_use], "city_gas_share"
            ).value_num
            parts = [
                (share, "gas", model_tech, "city gas share"),
                (1 - share, "oil", "oil boiler", "LPG share"),
            ]
        else:
            parts = [(1.0, carrier, model_tech, None)]

        for factor, part_carrier, part_tech, label in parts:
            row = dict(base, model_carrier=part_carrier, model_technology=part_tech)
            for name, values in (
                ("equipment_count", units),
                ("input_capacity", inputs),
                ("thermal_capacity", thermal),
            ):
                suffix = "_mw" if name != "equipment_count" else ""
                row[name + suffix] = values["value_num"] * factor
                row[name + "_low" + suffix] = values["low_num"] * factor
                row[name + "_high" + suffix] = values["high_num"] * factor
            row["notes"] = (
                "; ".join(
                    notes
                    + (
                        [f"{label} {factor:.2f} of units (EDMC FY2023 energy shares)"]
                        if label
                        else []
                    )
                )
                or None
            )
            rows.append(row)

    national = pd.DataFrame(rows, columns=STOCK_COLUMNS)
    stock = pd.concat([national, distribute(national, survey)], ignore_index=True)

    count_columns = [c for c in STOCK_COLUMNS if c.startswith("equipment_count")]
    stock[count_columns] = stock[count_columns].round(-3)
    capacity_columns = [c for c in STOCK_COLUMNS if c.endswith("_mw")]
    stock[capacity_columns] = stock[capacity_columns].round(0)
    return stock


def distribute(national, survey):
    """
    Regional and city-class rows for technologies with survey data.

    Each national row is split by the area's share of units in use: units
    per household in the area times the area's household weight. National
    fuel splits (city gas / LPG) and split shares between technologies
    sharing a survey item are applied unchanged.
    """
    specs = {**SURVEY_DISTRIBUTION, **SURVEY_STOCK}
    numeric = [
        c
        for c in STOCK_COLUMNS
        if c.startswith(("equipment_count", "input_", "thermal_"))
    ]
    rows = []
    for level in ("region", "city_class"):
        for technology, spec in specs.items():
            per_household, weight = survey_per_household(survey, spec, level)
            share = per_household * weight / (per_household * weight).sum()
            for _, row in national[national.technology == technology].iterrows():
                for area, factor in share.items():
                    new = row.copy()
                    new[numeric] = row[numeric] * factor
                    new["geography"], new["geography_level"] = area, level
                    new["notes"] = "; ".join(
                        filter(
                            None,
                            [
                                f"{factor:.3f} of national units, by MOE table {spec[0]} "
                                f"units in use per area",
                                row.notes if isinstance(row.notes, str) else None,
                            ],
                        )
                    )
                    rows.append(new)
    return pd.DataFrame(rows, columns=STOCK_COLUMNS)


# --- Heat production -------------------------------------------------------


def build_heat_production(sources=None):
    """
    Residential final energy and useful heat by fuel and end use, FY2023.

    Energy per household (HPTCJ section 7, from EDMC) times households.
    Useful heat applies a conversion efficiency per fuel; electricity is not
    converted, because its split between heat pumps (COP > 1) and resistive
    heating is unknown.
    """
    sources = sources or load_sources()
    end_use = sources["hptcj_end_use"]
    assumptions = load_assumptions()
    households = _assumption(assumptions, "*", "households")
    carriers = {
        "electricity": "electricity",
        "solar": "solar thermal",
        "coal etc.": "coal and other",
        "city gas": "gas",
        "LPG": "oil",
        "kerosene": "oil",
    }
    rows = []
    for _, r in end_use.iterrows():
        gwh = {b: r.mcal_per_household * KWH_PER_MCAL * households[b] for b in BOUNDS}
        row = dict(
            reference_year=REFERENCE_YEAR,
            geography="JP",
            sector="residential",
            end_use=r.end_use,
            fuel=r.fuel,
            model_carrier=carriers[r.fuel],
            final_energy_gwh=gwh["value_num"],
            final_energy_low_gwh=gwh["low_num"],
            final_energy_high_gwh=gwh["high_num"],
            source_id=f"{r.source_id}; assumptions.csv",
        )
        try:
            eff = _assumption(assumptions, r.fuel, "conversion_efficiency")
            row.update(
                conversion_efficiency=eff.value_num,
                useful_heat_gwh=gwh["value_num"] * eff.value_num,
                useful_heat_low_gwh=gwh["low_num"] * eff.low_num,
                useful_heat_high_gwh=gwh["high_num"] * eff.high_num,
            )
        except KeyError:
            row["notes"] = (
                "useful heat not estimated: heat pump / resistive split unknown"
            )
        rows.append(row)
    df = pd.DataFrame(rows)
    df[[c for c in df.columns if c.endswith("_gwh")]] = df.filter(like="_gwh").round(0)
    return df


# --- Model comparison ------------------------------------------------------


def compare_with_model(stock):
    """
    National capacity by technology group vs. model, input and output side.

    Model capacities are link capacities (``p_nom_opt``), i.e. on the input
    side; output = input x model efficiency. Rows flagged as not comparable
    (instantaneous water heaters, personal heating) or without a model
    equivalent are left out.
    """
    model = pd.read_csv(DATA_DIR / "model_capacities_2023.csv")
    model["group"] = model.technology.map(COMPARISON_GROUPS)
    model = model.groupby("group")[["capacity_input_gw", "capacity_output_gw"]].sum()

    ref = stock[
        (stock.geography_level == "national")
        & ~stock.coverage_flag.str.contains("not comparable|no model equivalent")
    ].copy()
    ref["group"] = ref.model_technology.map(COMPARISON_GROUPS)
    columns = [
        c for c in STOCK_COLUMNS if c.startswith(("input_capacity", "thermal_capacity"))
    ]
    ref = ref.groupby("group")[columns].sum().div(1e3)
    ref.columns = [c.replace("_mw", "_gw") for c in ref.columns]
    return model.join(ref, how="outer")


if __name__ == "__main__":
    if "--sources-only" in sys.argv:
        for name, df in load_sources().items():
            df.to_csv(RAW_DIR / f"{name}.csv", index=False)
            print(f"wrote {len(df)} rows to {RAW_DIR / f'{name}.csv'}")
        sys.exit()

    sources = load_sources()
    stock = build_stock(sources)
    stock.to_csv(DATA_DIR / "heating_stock_2023.csv", index=False)
    build_heat_production(sources).to_csv(
        DATA_DIR / "heat_production_2023.csv", index=False
    )
    pd.set_option("display.width", 200)
    print(compare_with_model(stock).round(1))
