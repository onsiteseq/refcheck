# CAPS-136 — реальный workflow: перенос аннотаций ClinVar в MAVISp

У [MAVISp](https://doi.org/10.1002/pro.70548) документирован перенос **аннотаций** ClinVar к белковым заменам, а не только поиск по белку. Проверена ревизия `d734326c496c6244e99b585ae727154081dc43b0` и поставляемый вместе с ней пример TP53. Никаких изменений в сторонних системах не делалось.

## Трассировка

1. В [опубликованной входной метатаблице Cancermuts](https://github.com/ELELAB/MAVISp/blob/d734326c496c6244e99b585ae727154081dc43b0/test_data/mavisp_python_package/TP53/simple_mode/cancermuts/metatable_pancancer_TP53.csv) поля `ref_aa`, `aa_position`, `alt_aa` задают белковый ключ для TP53. В [коде модуля](https://github.com/ELELAB/MAVISp/blob/d734326c496c6244e99b585ae727154081dc43b0/mavisp/modules.py#L1872-L1885) эти поля конкатенируются, ставятся индексом, а классификации и идентификаторы [переименовываются в выходные колонки](https://github.com/ELELAB/MAVISp/blob/d734326c496c6244e99b585ae727154081dc43b0/mavisp/modules.py#L1926-L1935).
2. [Код построения выходной таблицы](https://github.com/ELELAB/MAVISp/blob/d734326c496c6244e99b585ae727154081dc43b0/mavisp/core.py#L289-L301) присоединяет колонки модуля по индексу белковых замен. Отдельный модуль [ClinVar](https://github.com/ELELAB/MAVISp/blob/d734326c496c6244e99b585ae727154081dc43b0/mavisp/modules.py#L1941-L1959) также образует белковый ключ и [группирует по нему](https://github.com/ELELAB/MAVISp/blob/d734326c496c6244e99b585ae727154081dc43b0/mavisp/modules.py#L2003-L2020); для примера ниже прослежён путь **через Cancermuts**, а не через этот отдельный модуль.
3. В [поставляемой таблице для веб-интерфейса TP53](https://github.com/ELELAB/MAVISp/blob/d734326c496c6244e99b585ae727154081dc43b0/test_data/mavisp_web_server/simple_mode/dataset_tables/TP53-simple_mode.csv) обе пары идентификаторов, исходных классификаций и геномных строк сохранены. Из 3 781 строки **53** содержат несколько Variation ID, из них в **31** поле germline interpretation содержит разные строки классификации. Это описательный подсчёт для одного примера, не доля ошибочных аннотаций или клинических конфликтов. Для двух строк ниже просмотрены точные геномные аллели и аннотации по их Variation ID в закреплённом ClinVar.

| Белковый ключ (строка вход → выход) | Геномный аллель (GRCh37) | Variation ID | Классификация ClinVar в снимке |
|---|---|---|---|
| `p.Cys124Ser` (973 → 643) | `NC_000017.10:g.7579316C>G` | [1021578](https://www.ncbi.nlm.nih.gov/clinvar/variation/1021578/) | Uncertain significance |
| `p.Cys124Ser` (973 → 643) | `NC_000017.10:g.7579317A>T` | [182926](https://www.ncbi.nlm.nih.gov/clinvar/variation/182926/) | Likely benign |
| `p.Gln192His` (2260 → 1927) | `NC_000017.10:g.7578273C>G` | [988617](https://www.ncbi.nlm.nih.gov/clinvar/variation/988617/) | Likely benign |
| `p.Gln192His` (2260 → 1927) | `NC_000017.10:g.7578273C>A` | [922531](https://www.ncbi.nlm.nih.gov/clinvar/variation/922531/) | Uncertain significance |

**Граница вывода:** MAVISp намеренно агрегирует сведения на уровне белка, сохраняет оба идентификатора и обе классификации. Мы не обнаружили и не утверждаем неверную классификацию MAVISp или ClinVar. Риск появляется при **обратном переносе**: внешняя система не может взять один класс из белковой строки и присвоить его конкретному геномному аллелю без отдельного сопоставления. В локальной проверке RefCheck для обеих пар возвращал `SAME` на диагонали и `DIFFERENT` для двух перекрёстных сравнений.

Рабочая фраза для Results (English):

> In the public MAVISp TP53 example, ClinVar annotations are joined at the protein-substitution level. For p.Cys124Ser and p.Gln192His, individual rows retain two distinct ClinVar Variation IDs with different germline classification strings, each traceable to a different genomic SNV. This aggregation is appropriate for a protein-centric resource, but extracting one classification from the aggregated row for an individual nucleotide allele requires an independent allele-level identity check.

## Воспроизведение

[Результат](../../results/mavisp_trace/trace.json) и [срез ClinVar](../../results/mavisp_trace/clinvar.tsv) сохранены. Срез извлечён по четырём Variation ID из `variant_summary.txt.gz` с SHA‑256 `1d910abfb5b576d92abcf042e118dd7ae1c6cf9e91382931093ae5555816206a` (как в CAPS-134/135). Используются только аннотации публичных вариантов.

Из `refcheck/`, без запуска стороннего кода:

```bash
set -euo pipefail
work=$(mktemp -d .lake/mavisp-trace.XXXXXXXX)
base=https://raw.githubusercontent.com/ELELAB/MAVISp/d734326c496c6244e99b585ae727154081dc43b0/test_data
curl -fsSL "$base/mavisp_python_package/TP53/simple_mode/cancermuts/metatable_pancancer_TP53.csv" \
  -o "$work/metatable_pancancer_TP53.csv"
curl -fsSL "$base/mavisp_web_server/simple_mode/dataset_tables/TP53-simple_mode.csv" \
  -o "$work/TP53-simple_mode.csv"
python3 -I experiments/mavisp_trace/trace.py --mavisp "$work" \
  --clinvar-extract results/mavisp_trace/clinvar.tsv | cmp results/mavisp_trace/trace.json -
```

[ProteinGym](https://github.com/OATML-Markslab/ProteinGym) рассматривался как пример белкового бенчмарка, но не использован как свидетельство переноса конкретной аннотации на конкретный аллель.
