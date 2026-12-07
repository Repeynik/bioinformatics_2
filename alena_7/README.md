# Сравнение предсказаний третичной структуры: AlphaFold2 vs ESMFold

## 1. Исходные данные и программы

**Последовательность** (100 а.о.):

```
MKRRQKRKHLENEESQETAEKGGGMSKSQEDALQPGSTRVAKGWSQGVGEVTSTSEYCSCVSSSRKLIHSGIQRIHRDSPQPQSPLAQVQERGETPPRSQ
```

| Этап | Программа | Где запускалось |
|---|---|---|
| Предсказание 1 | **AlphaFold2** (ColabFold v1.6.3, `alphafold2_ptm`, MSA: MMseqs2 UniRef+Env, без шаблонов, 3 рецикла, без relax) | [AlphaFold2.ipynb](https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb), Colab T4 |
| Предсказание 2 | **ESMFold** (`facebook/esmfold_v1`) | [ESMFold.ipynb](https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/ESMFold.ipynb), Colab T4 |
| Выравнивание | **jCE** (Combinatorial Extension, BioJava) | [rcsb.org/alignment](https://www.rcsb.org/alignment), Chain A / Chain A |
| Визуализация | **PyMOL** 3.x (+ встроенный Mol* на странице RCSB) | — |

> **Замечание по ESMFold.** В текущем рантайме Colab (Python 3.13) ячейка `install` из ноутбука не может поставить `openfold`, и ячейка `run ESMFold` падает с `ModuleNotFoundError: No module named 'openfold'` (трейсбэк сохранён в .ipynb). Поэтому в конец того же ноутбука добавлена ячейка, которая запускает **ту же модель ESMFold v1** через HuggingFace `transformers` (`EsmForProteinFolding`), где openfold не нужен. Прогон шёл на GPU Tesla T4, его вывод тоже сохранён в ноутбуке.

## 2. Структура репозитория

```
1_predictions/
  alphafold2/
    AlphaFold2.ipynb                 # ноутбук с выводом
    af2_lab_rank001.pdb              # лучшая модель (rank_001, model_1) — использована для выравнивания
    af2_lab_d9b0d.result.zip         # полный архив ColabFold (все 5 моделей, MSA, PAE, log, config)
    af2_lab_d9b0d/                   # распакованный архив (без промежуточной папки _env)
  esmfold/
    ESMFold.ipynb                    # ноутбук с выводом
    esmfold_lab.pdb                  # предсказание ESMFold
2_alignment_jCE/
  rcsb_jCE_request.json              # запрос к RCSB Alignment (метод ce, параметры)
  rcsb_jCE_response.json             # полный ответ сервера (регионы, матрицы, метрики)
  rcsb_result_permalink.txt          # постоянная ссылка на результат
  superposed_structures_mmcif.zip    # Export → Superposed Structures (mmCIF)
  superposed/                        # распакованные mmCIF после суперпозиции
  sequence_alignment.fasta           # Export → Sequence Alignment (FASTA)
  transformation_matrices.json       # Export → Transformation Matrices
  jCE_superposition_ESMFold_A_AF2_B.pdb  # оба выровненных файла в одном PDB: цепь A = ESMFold, цепь B = AF2
3_pymol/
  jCE_ESMFold_vs_AF2.pse             # сессия PyMOL
  make_session.pml                   # скрипт, которым собрана сессия
4_screenshots/
  01_rcsb_alignment_jCE_result.jpg   # выдача RCSB (таблица метрик + 3D, оранжевый = ESMFold, синий = AF2)
  02_pymol_by_chain_view1.png        # PyMOL, раскраска по цепям: A (ESMFold) оранжевая, B (AF2) голубая
  03_pymol_by_chain_view2.png        # то же, поворот на 90°
  04_pymol_aligned_regions_zoom.png  # крупный план участков, которые jCE поставил в соответствие
```

## 3. Результаты

### Уверенность моделей

| | средний pLDDT | остатков с pLDDT > 70 | остатков с pLDDT < 50 | pTM | вторичная структура (PyMOL `dss`) |
|---|---|---|---|---|---|
| AlphaFold2 (rank_001) | **60.7** | 22 | 14 | **0.13** | вся цепь — клубок (coil) |
| ESMFold | **41.8** | 1 | 89 | — | одна короткая α-спираль (а.о. 27–33), остальное — клубок |

Остальные модели AF2 (rank 2–5) имеют pLDDT 55.8–60.6 и pTM 0.10–0.13, то есть уверенной укладки нет ни в одной. MSA содержит ~300 последовательностей.

### Выравнивание jCE (RCSB, Chain A ↔ Chain A)

| Метрика | Значение |
|---|---|
| RMSD | **5.13 Å** |
| TM-score | **0.18** |
| Выровнено пар остатков | **40 из 100** |
| Идентичность в выравнивании | **15 %** (при идентичных последовательностях!) |
| Сопоставленные участки | ESMFold 50–83, 87–92 ↔ AF2 14–28, 43–67 |

Для контроля (без последовательностного соответствия jCE):
* TM-align (`tmtools`): TM-score = 0.23, RMSD = 3.74 Å на выровненной части;
* наложение всех 100 Cα «один к одному» (Kabsch): RMSD = **37.4 Å**.

## 4. Выводы

1. **Предсказания не совпадают.** TM-score 0.18 (по jCE) и 0.23 (по TM-align) ниже порога ~0.3, за которым начинается сходство выше случайного; одинаковую укладку принято говорить при TM > 0.5. Если наложить цепи остаток к остатку, RMSD составляет 37 Å, то есть модели — это два разных «клубка».
2. **Те 40 «выровненных» остатков — геометрическое совпадение, а не общая структура.** Последовательности идентичны, но jCE сопоставил *разные* участки цепи (ESMFold 50–92 с AF2 14–67, сдвиг на 25–35 остатков), поэтому идентичность в выравнивании всего 15 %. Алгоритм просто нашёл два похожих по форме вытянутых фрагмента. Похоже на то, как два случайно брошенных на стол шнурка в паре мест лягут параллельно, хотя «формы» у шнурков нет.
3. **Обе модели говорят, что белок, скорее всего, внутренне неупорядочен (IDP/IDR).** Низкий pLDDT (у ESMFold ниже 50 почти по всей длине, у AF2 около 60), pTM 0.13 и почти полное отсутствие вторичной структуры согласуются с составом последовательности: много K/R на N-конце, много S/Q/P/G и мало гидрофобных остатков. Для таких участков низкий pLDDT — это не ошибка, а надёжный признак неупорядоченности. Координаты в таких моделях физического смысла не несут, поэтому и совпадать им незачем.
4. **Где модели расходятся.** AF2 чуть увереннее (за счёт MSA), но тоже не даёт укладки. ESMFold работает без MSA и предсказывает короткую спираль в районе 27–33 (KSQEDAL) с низкой уверенностью. В модели AF2 этой спирали нет, так что считать её надёжным элементом нельзя.
5. **Итог.** Сравнивать модели по RMSD/TM здесь корректно только как подтверждение того, что обе они не дают устойчивой третичной структуры. Сравнивать стоит профили pLDDT: они согласованно указывают на неупорядоченность.

## 5. Воспроизведение

```bash
# открыть сессию
pymol 3_pymol/jCE_ESMFold_vs_AF2.pse
# или собрать её заново
cd 3_pymol && pymol make_session.pml
```

Результат выравнивания можно повторно открыть по ссылке из `2_alignment_jCE/rcsb_result_permalink.txt`.
