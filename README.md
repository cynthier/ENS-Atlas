# ENS-Atlas

Interactive static single-cell RNA-seq explorer for the **Enteric Nervous System (ENS)**, hosted directly on GitHub Pages at **https://cynthier.github.io/ENS-Atlas/**.

## Integrated Atlases (200,914 cells total)

| Dataset | Cells | Genes | Studies | Highlights |
|---|---:|---:|---:|---|
| **Human ENS (In Vivo)** (`human_invivo`) | 58,132 | 29,980 | 6 | 1st trimester to adult (`age_stage`), 11 curated cell types + 14 SCCAF-refined neuronal subtypes (`neuron_subtype`, `predicted_ENC`, `predicted_branch`), BBKNN / Harmony / Unintegrated UMAPs |
| **Human ENS (In Vitro)** (`human_invitro`) | 36,462 | 31,180 | 4 | hPSC/ganglioid differentiation (D4–D42) & primary human gut neurospheres, 8 curated cell types + 13 SCCAF-refined neuronal subtypes (`neuron_subtype`, `subcluster_group`), BBKNN & pre-BBKNN UMAPs |
| **Mouse ENS (Full Atlas)** (`mouse_ens`) | 106,320 | 19,660 | 15 | Embryonic (E9.5) through postnatal and adult, spanning Glial, Progenitor & Neuronal lineages (`new_lineage`) plus 16 refined neuronal subtypes (`neuron_subtype`: Neuroblasts, ENC1–ENC12, mesoderm-derived neurons) merged from neuronal subclustering |

## Methodology & Data Architecture

- **Unified Normalization (`CP10K + log1p`)**: All three datasets are normalized to 10,000 counts per cell followed by `log1p`, ensuring comparable expression scales across FeaturePlots, DotPlots, ViolinPlots, and side-by-side Dataset Comparisons.
- **Cross-Species 1:1 Orthology**: Built-in human–mouse 1:1 orthology table (`data/orthologs.json`) derived from MGI `HOM_MouseHumanSequence.rpt` plus curated ENS mappings (e.g. `TAC3 ↔ Tac2`, `TUBB ↔ Tubb5`, `SELENOW ↔ Sepw1`).
- **v2 Columnar Gene-Sharded Format (`ENS2`)**: Expression matrices are stored in gzip-compressed 64-gene shards (`data/<id>-<k>.bin`) with `O(1)` shard offset tables, LEB128 varint delta-encoded `uint32` cell indices (supporting >100k cells with no 65,535-cell cap), and per-gene 8-bit quantization (`1..255`, exact `% expressing`, ≤0.39% max relative error).

## Rebuilding Data Shards

```bash
python3 scripts/build_atlas.py --out-dir data --ortholog-rpt path/to/HOM_MouseHumanSequence.rpt --workers 8
```

## Local Preview

```bash
python3 -m http.server 8000
# Open http://localhost:8000
```
