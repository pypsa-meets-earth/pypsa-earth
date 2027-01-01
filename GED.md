# GED — Global Energy District

> Cenário de ilhas nucleares com plataformas offshore de distribuição,
> construído sobre o **PyPSA-Earth** seguindo suas convenções formais.

## Visão geral

O **GED (Global Energy District)** é o projeto central deste repositório. Ele
modela:

1. **100 ilhas** (`buses` `GED island 001` … `GED island 100`);
2. **10 usinas nucleares por ilha**, todas com a **mesma capacidade**
   (1 GW cada, 1000 usinas no total), naming `GED nuclear <ilha>-<usina>`;
3. **Plataformas no mar** (`GED platform 001` … `GED platform 100`), uma por
   ilha, que coletam a energia das usinas e **controlam a distribuição para o
   mundo** através de um backbone HVDC em anel ligando plataforma a plataforma.

## Formato formal (PyPSA-Earth)

O modelo segue as convenções do PyPSA-Earth oficial:

- **Configuração**: `config.ged.yaml` no formato de cenário do repositório
  base (`config.yaml` + overlay de cenário), com todas as opções sob a chave
  `GED:`.
- **Script**: `scripts/ged_nuclear_islands.py` no estilo dos scripts
  `scripts/add_electricity.py` etc. — função `build(n, cfg)` que modifica um
  `pypsa.Network` em lugar, e bloco `__main__` com argparse para uso CLI.
- **Elementos PyPSA** usados segundo as convenções do núcleo PyPSA:
  - `Bus` com `carrier` próprio (`island`, `offshore platform`);
  - `Generator` com `carrier: nuclear`, `p_nom`, `marginal_cost`,
    `build_year`, `lifetime`;
  - `Store` nas plataformas (armazenamento local);
  - `Link` para coletores ilha→plataforma e backbone `world grid`
    (`p_nom`, `p_min_pu=-1.0` para HVDC bidirecional, `efficiency`).

## Topologia

```
[10 usinas nucleares] ── coletor ──> [Plataforma GED i] ── HVDC ──> [Próxima plataforma] ...
        (ilha i)                        (controle da                 (backbone em anel,
                                         distribuição                 100 links, extensível)
                                         para o mundo)
```

- Coletor: capacidade = 10 usinas × 1 GW = 10 GW por ilha.
- Backbone: 100 links HVDC em anel (plataforma k → k+1, com wrap),
  `p_nom_extendable: true` para permitir expansão.

## Como usar

```bash
# 1. Copie o cenário de configuração
#    (ou selecione config.ged.yaml no fluxo Snakefmt)

# 2. Sobre uma rede já resolvida
python scripts/ged_nuclear_islands.py \
    --network networks/network.ged.nc \
    --config config.ged.yaml
```

Ou em Python:

```python
import pypsa
from ged_nuclear_islands import build

n = pypsa.Network("networks/network.ged.nc")
build(n)          # usa os defaults do módulo
n.export()
```

## Estrutura de nomes

| Elemento | Convenção | Exemplo |
|---|---|---|
| Ilha | `GED island <NNN>` | `GED island 042` |
| Usina nuclear | `GED nuclear <NNN>-<PP>` | `GED nuclear 042-07` |
| Plataforma | `GED platform <NNN>` | `GED platform 042` |
| Coletor | `GED collector <NNN>` | `GED collector 042` |
| Backbone | `GED world grid <NNN>` | `GED world grid 042` |

## Contagem

- Ilhas: **100**
- Usinas nucleares: 100 × 10 = **1000**, todas com 1 GW (idênticas)
- Plataformas offshore: **100**
- Links HVDC no backbone: **100** (anel) + **100** coletores
