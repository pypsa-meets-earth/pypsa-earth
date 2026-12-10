<!--
SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors

SPDX-License-Identifier: CC-BY-4.0
-->

# Raw source files

Source files are not committed. Download them into this folder:

| File | URL |
|---|---|
| `hptcj_databook_2024.pdf` | https://www.hptcj.or.jp/download/assets/pdf/DataBook_2024.pdf |
| `hptcj_databook_2025.pdf` | https://www.hptcj.or.jp/download/assets/datebook2025.pdf |
| `moe_kateico2_fy2023_t2-1.xlsx` | https://www.e-stat.go.jp/stat-search/file-download?statInfId=000040277707&fileKind=4 |
| `moe_kateico2_fy2023_t2-3.xlsx` | https://www.e-stat.go.jp/stat-search/file-download?statInfId=000040277709&fileKind=4 |
| `moe_kateico2_fy2023_t2-5.xlsx` | https://www.e-stat.go.jp/stat-search/file-download?statInfId=000040277711&fileKind=4 |
| `moe_kateico2_fy2023_t3-1.xlsx` | https://www.e-stat.go.jp/stat-search/file-download?statInfId=000040277713&fileKind=4 |

To write the extracted tables (`hptcj_shipments.csv`, `hptcj_end_use.csv`,
`moe_survey.csv`), run:

```bash
python scripts/non_workflow/build_japan_heating_stock.py --sources-only
```
