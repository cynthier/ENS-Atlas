#!/usr/bin/env python3
"""
ENS-Atlas v2 Static Atlas Compiler

Compiles processed single-cell AnnData (.h5ad) files into browser-ready
static JSON metadata, MGI/HGNC 1:1 human-mouse orthology table, and
v2 gene-sharded compressed binary expression files (.bin, gzipped).

Binary shard format ('ENS2', gzip-compressed, chunk=64 genes per shard):
  - Magic:   4 bytes ASCII 'ENS2'
  - Count:   uint16 LE (number of genes in this shard)
  - Offsets: uint32 LE[count + 1] (byte offset of each gene record from byte 0)
  - Per-gene record [offsets[j], offsets[j+1]):
      * mask:          uint16 LE (bitmask of measured layers; 1 for single-layer)
      * nnz:           uint32 LE (number of non-zero cells; no 65,535 limit)
      * vmax:          float32 LE (max log1p(CP10K) value across non-zero cells)
      * varint_deltas: unsigned LEB128 varint-encoded deltas of sorted cell indices
      * qvals:         uint8[nnz] quantized in 1..255 -> value = vmax * (q / 255.0)
"""

import argparse
import csv
import gzip
import json
import os
import struct
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp


MAGIC = b"ENS2"
CHUNK_SIZE = 64

# Curated ENS 1:1 mouse -> human ortholog overrides verified in cross-dataset analysis
CURATED_M2H = {
    "Tubb5": "TUBB",
    "Tac2": "TAC3",
    "H3f3a": "H3-3A",
    "H3f3b": "H3-3B",
    "Sepw1": "SELENOW",
    "1110008P14Rik": "C9orf16",
    "2010300C02Rik": "C2orf88",
}

VIVO_AGE_STAGE_MAP = {
    "6.1Wk": "1st Trimester (6–13 pcw)",
    "6.7Wk": "1st Trimester (6–13 pcw)",
    "6.9Wk": "1st Trimester (6–13 pcw)",
    "7.4Wk": "1st Trimester (6–13 pcw)",
    "7.9Wk": "1st Trimester (6–13 pcw)",
    "8.4Wk": "1st Trimester (6–13 pcw)",
    "9.2Wk": "1st Trimester (6–13 pcw)",
    "9.9Wk": "1st Trimester (6–13 pcw)",
    "10Wk": "1st Trimester (6–13 pcw)",
    "10.2Wk": "1st Trimester (6–13 pcw)",
    "11.1Wk": "1st Trimester (6–13 pcw)",
    "12Wk": "1st Trimester (6–13 pcw)",
    "6-13_first_trimester": "1st Trimester (6–13 pcw)",
    "Carnegie stage 22": "1st Trimester (6–13 pcw)",
    "10th week post-fertilization stage": "1st Trimester (6–13 pcw)",
    "11th week post-fertilization stage": "1st Trimester (6–13 pcw)",
    "13th week post-fertilization stage": "1st Trimester (6–13 pcw)",
    "15Wk": "2nd Trimester / Preterm (14–31 pcw)",
    "16Wk": "2nd Trimester / Preterm (14–31 pcw)",
    "17Wk": "2nd Trimester / Preterm (14–31 pcw)",
    "14-20_second_trimester": "2nd Trimester / Preterm (14–31 pcw)",
    "23-31_preterm": "2nd Trimester / Preterm (14–31 pcw)",
    "14th week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "16th week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "17th week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "18th week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "19th week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "20th week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "21st week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "23rd week post-fertilization stage": "2nd Trimester / Preterm (14–31 pcw)",
    "2": "Infant (2–10 mo)",
    "3": "Infant (2–10 mo)",
    "4": "Infant (2–10 mo)",
    "5": "Infant (2–10 mo)",
    "10": "Infant (2–10 mo)",
    "18-34": "Adult (18–90 yr)",
    "35-54": "Adult (18–90 yr)",
    "55-74": "Adult (18–90 yr)",
    "75+": "Adult (18–90 yr)",
    "Adult": "Adult (18–90 yr)",
    "Adult_pooled_35-90yr": "Adult (18–90 yr)",
    "35yr": "Adult (18–90 yr)",
    "42yr": "Adult (18–90 yr)",
    "53yr": "Adult (18–90 yr)",
    "56yr": "Adult (18–90 yr)",
    "59yr": "Adult (18–90 yr)",
    "60yr": "Adult (18–90 yr)",
    "62yr": "Adult (18–90 yr)",
    "70yr": "Adult (18–90 yr)",
    "72yr": "Adult (18–90 yr)",
    "78yr": "Adult (18–90 yr)",
    "82yr": "Adult (18–90 yr)",
    "85yr": "Adult (18–90 yr)",
    "90yr": "Adult (18–90 yr)",
    "nan": "Unknown",
    "": "Unknown",
}

MOUSE_AGE_STAGE_MAP = {
    "E9.5": "Embryonic",
    "E10.5": "Embryonic",
    "E12.5": "Embryonic",
    "E13.5": "Embryonic",
    "E14.5": "Embryonic",
    "E15.5": "Embryonic",
    "E17.5": "Embryonic",
    "E18.5": "Embryonic",
    "P5": "Postnatal",
    "P7": "Postnatal",
    "P10": "Postnatal",
    "P14": "Postnatal",
    "P16-18": "Postnatal",
    "P19, P21": "Postnatal",
    "P19_P21": "Postnatal",
    "P20": "Postnatal",
    "P21": "Postnatal",
    "P21, P23": "Postnatal",
    "P21_P23": "Postnatal",
    "P24": "Adult",
    "W7": "Adult",
    "P60": "Adult",
    "P180": "Adult",
    "Adult": "Adult",
}


def decode_str_array(arr) -> list[str]:
    out = []
    for x in arr:
        if isinstance(x, (bytes, np.bytes_)):
            out.append(x.decode("utf-8", errors="replace"))
        else:
            out.append(str(x))
    return out


def read_h5_index(grp) -> list[str]:
    idx_col = grp.attrs.get("_index", "_index")
    if isinstance(idx_col, bytes):
        idx_col = idx_col.decode("utf-8")
    return decode_str_array(grp[idx_col][:])


def read_h5_obs_col(obs_grp, col: str) -> list[str]:
    obj = obs_grp[col]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = decode_str_array(obj["categories"][:])
        codes = obj["codes"][:]
        return [cats[c] if c >= 0 else "" for c in codes]
    arr = obj[:]
    return decode_str_array(arr)


def clean_label(val: str, missing_label: str = "(Not specified)") -> str:
    if val is None:
        return missing_label
    s = " ".join(str(val).strip().split())
    if not s or s.lower() in ("nan", "none", "na", "null"):
        return missing_label
    return s


def dict_encode(values: list[str], preferred_order: list[str] | None = None) -> dict:
    seen = {}
    labels = []
    if preferred_order:
        present = set(values)
        for item in preferred_order:
            if item in present and item not in seen:
                seen[item] = len(labels)
                labels.append(item)
    counts = pd.Series(values).value_counts()
    for item in counts.index.tolist():
        if item not in seen:
            seen[item] = len(labels)
            labels.append(item)
    codes = [seen[v] for v in values]
    return {"labels": labels, "codes": codes}


def encode_varint_u32(deltas: np.ndarray) -> bytes:
    n = deltas.size
    if n == 0:
        return b""
    max_d = int(deltas.max())
    if max_d < 128:
        return deltas.astype(np.uint8).tobytes()
    lens = np.ones(n, dtype=np.int32)
    lens += (deltas >= (1 << 7))
    lens += (deltas >= (1 << 14))
    lens += (deltas >= (1 << 21))
    lens += (deltas >= (1 << 28))
    total = int(lens.sum())
    out = np.empty(total, dtype=np.uint8)
    pos = np.empty(n, dtype=np.int64)
    pos[0] = 0
    if n > 1:
        np.cumsum(lens[:-1], out=pos[1:])
    m1 = lens > 1
    out[pos] = (deltas & 0x7F) | (m1.astype(np.uint8) << 7)
    if m1.any():
        d1 = deltas[m1] >> 7
        p1 = pos[m1] + 1
        m2 = lens[m1] > 2
        out[p1] = (d1 & 0x7F) | (m2.astype(np.uint8) << 7)
        if m2.any():
            d2 = d1[m2] >> 7
            p2 = p1[m2] + 1
            m3 = lens[m1][m2] > 3
            out[p2] = (d2 & 0x7F) | (m3.astype(np.uint8) << 7)
            if m3.any():
                d3 = d2[m3] >> 7
                p3 = p2[m3] + 1
                m4 = lens[m1][m2][m3] > 4
                out[p3] = (d3 & 0x7F) | (m4.astype(np.uint8) << 7)
                if m4.any():
                    out[p3[m4] + 1] = (d3[m4] >> 7) & 0x7F
    return out.tobytes()


def load_cp10k_log1p_csr_inplace(path: str, source: str) -> tuple[sp.csr_matrix, list[str], list[str]]:
    """Load sparse matrix in row chunks and normalize in-place to float32 CP10K + log1p."""
    t0 = time.time()
    with h5py.File(path, "r") as f:
        obs_names = read_h5_index(f["obs"])
        var_names = read_h5_index(f["var"])
        grp = f["layers"]["counts"] if source == "layers/counts" else f["X"]
        n_obs, n_vars = (int(x) for x in grp.attrs["shape"])
        indptr = grp["indptr"][:].astype(np.int64)
        total_nnz = int(indptr[-1])
        indices = grp["indices"][:].astype(np.int32)
        data = np.empty(total_nnz, dtype=np.float32)

        step = 10000
        for r0 in range(0, n_obs, step):
            r1 = min(r0 + step, n_obs)
            p0, p1 = int(indptr[r0]), int(indptr[r1])
            chunk = grp["data"][p0:p1].astype(np.float64)
            if source == "X_expm1_renorm":
                np.expm1(chunk, out=chunk)
            elif source != "layers/counts":
                raise ValueError(f"Unknown matrix source: {source}")
            local_ptr = indptr[r0 : r1 + 1] - p0
            rnnz = np.diff(local_ptr)
            rs = np.zeros(r1 - r0, dtype=np.float64)
            nonempty = rnnz > 0
            if nonempty.any():
                rs[nonempty] = np.add.reduceat(chunk, local_ptr[:-1][nonempty])
            scale = np.where(rs > 0, 1e4 / rs, 0.0)
            chunk *= np.repeat(scale, rnnz)
            np.log1p(chunk, out=chunk)
            data[p0:p1] = chunk.astype(np.float32)

    csr = sp.csr_matrix((data, indices, indptr), shape=(n_obs, n_vars))
    csr.eliminate_zeros()
    print(
        f"  Loaded & normalized CP10K+log1p CSR {csr.shape} nnz={csr.nnz:,} "
        f"max={float(csr.data.max()) if csr.nnz else 0:.4f} in {time.time() - t0:.1f}s"
    )
    return csr, obs_names, var_names


def write_shard_from_csc(
    out_path: Path,
    csc: sp.csc_matrix,
    local_start: int,
    local_end: int,
    mask: int = 1,
) -> int:
    count = local_end - local_start
    records = []
    for g in range(local_start, local_end):
        s, e = int(csc.indptr[g]), int(csc.indptr[g + 1])
        rows = csc.indices[s:e].astype(np.uint32, copy=False)
        vals = csc.data[s:e].astype(np.float32, copy=False)
        nnz = int(rows.size)
        if nnz > 0:
            vmax = float(vals.max())
            if vmax > 0.0:
                deltas = np.empty_like(rows)
                deltas[0] = rows[0]
                if nnz > 1:
                    deltas[1:] = rows[1:] - rows[:-1]
                vbytes = encode_varint_u32(deltas)
                qvals = np.clip(np.rint(vals * (255.0 / vmax)), 1, 255).astype(np.uint8)
                rec = struct.pack("<HIf", mask, nnz, vmax) + vbytes + qvals.tobytes()
            else:
                rec = struct.pack("<HIf", mask, 0, 0.0)
        else:
            rec = struct.pack("<HIf", mask, 0, 0.0)
        records.append(rec)

    header_len = 4 + 2 + 4 * (count + 1)
    offsets = [header_len]
    for rec in records:
        offsets.append(offsets[-1] + len(rec))

    buf = bytearray(offsets[-1])
    buf[0:4] = MAGIC
    struct.pack_into("<H", buf, 4, count)
    struct.pack_into(f"<{count + 1}I", buf, 6, *offsets)
    for rec, off in zip(records, offsets[:-1]):
        buf[off : off + len(rec)] = rec

    compressed = gzip.compress(bytes(buf), compresslevel=6, mtime=0)
    out_path.write_bytes(compressed)
    return len(compressed)


def export_shards_banded(
    dataset_id: str,
    csr: sp.csr_matrix,
    out_dir: Path,
    chunk_size: int = CHUNK_SIZE,
    band_shards: int = 64,
    workers: int = 8,
) -> tuple[int, int]:
    """Convert CSR to CSC in gene bands to keep peak memory low, writing shards in parallel."""
    t0 = time.time()
    n_vars = csr.shape[1]
    n_shards = (n_vars + chunk_size - 1) // chunk_size
    band_genes = band_shards * chunk_size
    total_bytes = 0

    for band_start in range(0, n_vars, band_genes):
        band_end = min(band_start + band_genes, n_vars)
        csc_band = csr[:, band_start:band_end].tocsc()
        csc_band.sort_indices()
        s0 = band_start // chunk_size
        s1 = (band_end + chunk_size - 1) // chunk_size

        def _task(shard_idx: int) -> int:
            g0 = shard_idx * chunk_size - band_start
            g1 = min(g0 + chunk_size, band_end - band_start)
            return write_shard_from_csc(out_dir / f"{dataset_id}-{shard_idx}.bin", csc_band, g0, g1)

        with ThreadPoolExecutor(max_workers=workers) as ex:
            total_bytes += sum(ex.map(_task, range(s0, s1)))

    print(
        f"  Wrote {n_shards} shards for {dataset_id}: "
        f"{total_bytes / 1e6:.2f} MB ({total_bytes / max(1, csr.nnz):.2f} B/nnz) "
        f"in {time.time() - t0:.1f}s"
    )
    return n_shards, total_bytes


def read_flat_embeddings(path: str, key_map: dict[str, str], decimals: int = 3) -> dict[str, list[float]]:
    embs = {}
    with h5py.File(path, "r") as f:
        for out_key, h5_key in key_map.items():
            arr = f["obsm"][h5_key][:, :2].astype(np.float64)
            embs[out_key] = np.round(arr.ravel(), decimals).tolist()
    return embs


def load_subcluster_map(sub_path: str, cols: list[str]) -> dict[str, dict[str, str]]:
    with h5py.File(sub_path, "r") as f:
        idx = read_h5_index(f["obs"])
        col_data = {c: read_h5_obs_col(f["obs"], c) for c in cols}
    return {c: dict(zip(idx, col_data[c])) for c in cols}


def build_human_invivo(out_dir: Path, workers: int) -> dict:
    print("\n[1/3] Building human_invivo ...")
    main_path = "/home/lfliuhku/projects/Integration/1_human_ens/vivo/codex_work/runs/ENS_20261230_S4_BBKNN/merged_adata_ENS_S4_bbknn.h5ad"
    sub_path = "/home/lfliuhku/projects/Integration/1_human_ens/vivo/codex_work/neuron_subclustering/runs/ENS_neuron_20261230/merged_adata_ENS_neuron_sccaf.h5ad"

    csr, obs_names, var_names = load_cp10k_log1p_csr_inplace(main_path, "layers/counts")
    sub_maps = load_subcluster_map(sub_path, ["sccaf_label", "predicted_ENC", "predicted_branch"])

    with h5py.File(main_path, "r") as f:
        obs = f["obs"]
        raw_cols = {
            c: read_h5_obs_col(obs, c)
            for c in [
                "celltype", "final_maintype", "subtype", "age", "dataset",
                "accession_author", "organ", "organ_detail", "sequencing_type",
                "platform_clean", "sorting",
            ]
        }

    celltype = [clean_label(v) for v in raw_cols["celltype"]]
    neuron_subtype = [
        clean_label(sub_maps["sccaf_label"][cid]) if cid in sub_maps["sccaf_label"] else ct
        for cid, ct in zip(obs_names, celltype)
    ]
    predicted_enc = [
        clean_label(sub_maps["predicted_ENC"][cid]) if cid in sub_maps["predicted_ENC"] else ct
        for cid, ct in zip(obs_names, celltype)
    ]
    predicted_branch = [
        clean_label(sub_maps["predicted_branch"][cid]) if cid in sub_maps["predicted_branch"] else ct
        for cid, ct in zip(obs_names, celltype)
    ]

    age_raw = [clean_label(v, "Unknown") for v in raw_cols["age"]]
    age_stage = [VIVO_AGE_STAGE_MAP.get(str(a).strip(), "Unknown") for a in raw_cols["age"]]

    stage_order = [
        "1st Trimester (6–13 pcw)",
        "2nd Trimester / Preterm (14–31 pcw)",
        "Infant (2–10 mo)",
        "Adult (18–90 yr)",
        "Unknown",
    ]
    unique_ns = set(neuron_subtype)
    ns_pref = []
    for i in range(14):
        ns_pref.extend(sorted([x for x in unique_ns if x.startswith(f"C{i}:")]))
    ns_pref.extend(["Glia", "ENCC/Glia", "Progenitor"])

    columns = {
        "celltype": dict_encode(celltype),
        "neuron_subtype": dict_encode(neuron_subtype, preferred_order=ns_pref),
        "predicted_ENC": dict_encode(predicted_enc),
        "predicted_branch": dict_encode(predicted_branch),
        "final_maintype": dict_encode([clean_label(v) for v in raw_cols["final_maintype"]]),
        "subtype": dict_encode([clean_label(v, "(Unannotated)") for v in raw_cols["subtype"]]),
        "age_stage": dict_encode(age_stage, preferred_order=stage_order),
        "age": dict_encode(age_raw),
        "dataset": dict_encode([clean_label(v) for v in raw_cols["dataset"]]),
        "accession_author": dict_encode([clean_label(v) for v in raw_cols["accession_author"]]),
        "organ": dict_encode([clean_label(v) for v in raw_cols["organ"]]),
        "organ_detail": dict_encode([clean_label(v) for v in raw_cols["organ_detail"]]),
        "sequencing_type": dict_encode([clean_label(v) for v in raw_cols["sequencing_type"]]),
        "platform_clean": dict_encode([clean_label(v) for v in raw_cols["platform_clean"]]),
        "sorting": dict_encode([clean_label(v) for v in raw_cols["sorting"]]),
    }

    embeddings = read_flat_embeddings(
        main_path,
        {"umap": "X_umap", "umap_harmony": "X_umap_harmony", "umap_unintegrated": "X_umap_unintegrated"},
    )

    n_shards, shard_bytes = export_shards_banded("human_invivo", csr, out_dir, CHUNK_SIZE, workers=workers)
    meta = {
        "id": "human_invivo",
        "name": "Human ENS (In Vivo)",
        "species": "human",
        "format": "ens2",
        "normalization": "CP10K + log1p (recomputed from raw counts)",
        "description": "Integrated human in vivo ENS atlas across 6 studies (1st trimester to adult), including 14 SCCAF-refined neuronal subtypes.",
        "n_cells": len(obs_names),
        "genes": var_names,
        "columns": columns,
        "embeddings": embeddings,
        "embedding_labels": {"umap": "UMAP (BBKNN)", "umap_harmony": "UMAP (Harmony)", "umap_unintegrated": "UMAP (Unintegrated)"},
        "celltype": "celltype",
        "sample": "dataset",
        "time": "age_stage",
        "group": "organ",
        "reduction": "umap",
        "n_layers": 1,
        "chunk": CHUNK_SIZE,
    }
    json_path = out_dir / "human_invivo.json"
    json_bytes = json.dumps(meta, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    json_path.write_bytes(json_bytes)
    print(f"  Wrote {json_path.name}: {len(json_bytes) / 1e6:.2f} MB")

    return {
        "id": "human_invivo",
        "name": "Human ENS (In Vivo)",
        "species": "human",
        "n_cells": len(obs_names),
        "n_genes": len(var_names),
        "n_shards": n_shards,
        "shard_bytes": shard_bytes,
        "json_bytes": len(json_bytes),
        "default_celltype": "celltype",
        "studies": len(columns["dataset"]["labels"]),
        "summary": "6 studies · 1st trimester to adult · 11 cell types + 14 refined neuronal subtypes",
        "genes": var_names,
    }


def build_human_invitro(out_dir: Path, workers: int) -> dict:
    print("\n[2/3] Building human_invitro ...")
    main_path = "/home/lfliuhku/projects/Integration/1_human_ens/invitro/codex_work/bbknnfolder/results/merged_adata_invitro_ENS_bbknn.h5ad"
    sub_path = "/home/lfliuhku/projects/Integration/1_human_ens/invitro/codex_work/neuron_subclustering/merged_adata_invitro_ENS_neuron_sccaf.h5ad"

    csr, obs_names, var_names = load_cp10k_log1p_csr_inplace(main_path, "layers/counts")
    sub_maps = load_subcluster_map(sub_path, ["sccaf_label", "subcluster_group"])

    with h5py.File(main_path, "r") as f:
        obs = f["obs"]
        raw_cols = {
            c: read_h5_obs_col(obs, c)
            for c in [
                "final_celltype", "final_maintype", "sccaf_cluster", "subtype", "age",
                "final_condition", "dataset", "accession_author", "sample_id", "tissue",
                "cell_line", "modality", "platform",
            ]
        }

    final_celltype = [clean_label(v) for v in raw_cols["final_celltype"]]
    final_maintype = [clean_label(v) for v in raw_cols["final_maintype"]]
    neuron_subtype = [
        clean_label(sub_maps["sccaf_label"][cid]) if cid in sub_maps["sccaf_label"] else ct
        for cid, ct in zip(obs_names, final_celltype)
    ]
    subcluster_group = [
        clean_label(sub_maps["subcluster_group"][cid]) if cid in sub_maps["subcluster_group"] else mt
        for cid, mt in zip(obs_names, final_maintype)
    ]

    unique_ns = set(neuron_subtype)
    ns_pref = []
    for i in range(13):
        ns_pref.extend(sorted([x for x in unique_ns if x.startswith(f"C{i}:")]))

    age_order = ["D4", "D6", "D10", "D15", "D38", "D42", "P2_PrimaryNeurosphere"]
    sccaf_order = [f"C{i}" for i in range(25)]

    columns = {
        "final_celltype": dict_encode(final_celltype),
        "neuron_subtype": dict_encode(neuron_subtype, preferred_order=ns_pref),
        "subcluster_group": dict_encode(subcluster_group),
        "final_maintype": dict_encode(final_maintype),
        "sccaf_cluster": dict_encode([clean_label(v) for v in raw_cols["sccaf_cluster"]], preferred_order=sccaf_order),
        "subtype": dict_encode([clean_label(v, "(Unannotated)") for v in raw_cols["subtype"]]),
        "age": dict_encode([clean_label(v) for v in raw_cols["age"]], preferred_order=age_order),
        "final_condition": dict_encode([clean_label(v) for v in raw_cols["final_condition"]]),
        "dataset": dict_encode([clean_label(v) for v in raw_cols["dataset"]]),
        "accession_author": dict_encode([clean_label(v) for v in raw_cols["accession_author"]]),
        "sample_id": dict_encode([clean_label(v) for v in raw_cols["sample_id"]]),
        "tissue": dict_encode([clean_label(v) for v in raw_cols["tissue"]]),
        "cell_line": dict_encode([clean_label(v, "(Primary / N/A)") for v in raw_cols["cell_line"]]),
        "modality": dict_encode([clean_label(v) for v in raw_cols["modality"]]),
        "platform": dict_encode([clean_label(v) for v in raw_cols["platform"]]),
    }

    embeddings = read_flat_embeddings(
        main_path,
        {"umap": "X_umap", "umap_before_bbknn": "X_umap_before_bbknn"},
    )

    n_shards, shard_bytes = export_shards_banded("human_invitro", csr, out_dir, CHUNK_SIZE, workers=workers)
    meta = {
        "id": "human_invitro",
        "name": "Human ENS (In Vitro)",
        "species": "human",
        "format": "ens2",
        "normalization": "CP10K + log1p (recomputed from raw counts)",
        "description": "Integrated human in vitro ENS atlas across 4 studies (hPSC/ganglioid differentiation and primary gut neurospheres), including 13 SCCAF-refined neuronal subclusters.",
        "n_cells": len(obs_names),
        "genes": var_names,
        "columns": columns,
        "embeddings": embeddings,
        "embedding_labels": {"umap": "UMAP (BBKNN)", "umap_before_bbknn": "UMAP (Before BBKNN)"},
        "celltype": "final_celltype",
        "sample": "dataset",
        "time": "age",
        "group": "final_condition",
        "reduction": "umap",
        "n_layers": 1,
        "chunk": CHUNK_SIZE,
    }
    json_path = out_dir / "human_invitro.json"
    json_bytes = json.dumps(meta, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    json_path.write_bytes(json_bytes)
    print(f"  Wrote {json_path.name}: {len(json_bytes) / 1e6:.2f} MB")

    return {
        "id": "human_invitro",
        "name": "Human ENS (In Vitro)",
        "species": "human",
        "n_cells": len(obs_names),
        "n_genes": len(var_names),
        "n_shards": n_shards,
        "shard_bytes": shard_bytes,
        "json_bytes": len(json_bytes),
        "default_celltype": "final_celltype",
        "studies": len(columns["dataset"]["labels"]),
        "summary": "4 studies · D4–D42 hPSC/ganglioid & primary neurospheres · 8 cell types + 13 refined neuronal subtypes",
        "genes": var_names,
    }


def build_mouse_ens(out_dir: Path, workers: int) -> dict:
    print("\n[3/3] Building mouse_ens (full Mouse ENS atlas) ...")
    main_path = "/home/lfliuhku/projects/Integration/BBKNN/merged_adata_processed2.h5ad"
    neu_path = "/home/lfliuhku/projects/Integration/BBKNN/1_neuronal_lineage/neuronal.h5ad"

    csr, obs_names, var_names = load_cp10k_log1p_csr_inplace(main_path, "X_expm1_renorm")
    neu_maps = load_subcluster_map(neu_path, ["anno", "cluster_neuron"])

    with h5py.File(main_path, "r") as f:
        obs = f["obs"]
        raw_cols = {
            c: read_h5_obs_col(obs, c)
            for c in [
                "new.lineage", "lineage", "celltype", "maintype", "cluster1",
                "age", "study", "author", "organ", "platform", "cellsorting_final",
            ]
        }

    new_lineage = [clean_label(v) for v in raw_cols["new.lineage"]]
    neuron_subtype = []
    cluster_neuron = []
    n_matched_neu = 0
    for cid, lin in zip(obs_names, new_lineage):
        if cid in neu_maps["anno"]:
            neuron_subtype.append(clean_label(neu_maps["anno"][cid]))
            cluster_neuron.append("N" + clean_label(neu_maps["cluster_neuron"][cid]))
            n_matched_neu += 1
        else:
            fallback = "Neuronal lineage (other)" if lin == "Neuronal lineage" else lin
            neuron_subtype.append(fallback)
            cluster_neuron.append(fallback)
    print(f"  Merged neuronal.h5ad fine annotations for {n_matched_neu:,} / {len(obs_names):,} mouse cells")

    authors = []
    for st, au in zip(raw_cols["study"], raw_cols["author"]):
        cleaned = clean_label(au, "")
        if not cleaned:
            cleaned = "In-house" if str(st).strip().lower() == "in-house" else "(Not specified)"
        authors.append(cleaned)

    ages = [clean_label(v) for v in raw_cols["age"]]
    stages = []
    unmapped = set()
    for a in ages:
        if a in MOUSE_AGE_STAGE_MAP:
            stages.append(MOUSE_AGE_STAGE_MAP[a])
        else:
            unmapped.add(a)
            stages.append("Unknown")
    if unmapped:
        print(f"  WARNING: unmapped mouse ages -> Unknown: {sorted(unmapped)}")

    lineage_order = ["Glial lineage", "Neuronal lineage", "Progenitor"]
    ns_order = [
        "Neuroblast_Bnc2", "Neuroblast_Etv1",
        "ENC1", "ENC2", "ENC3", "ENC4",
        "ENC5", "ENC6", "ENC7_Pyy+", "ENC7_Pyy-",
        "ENC8", "ENC9", "ENC10", "ENC11", "ENC12",
        "Mesoderm-derived neuron",
        "Neuronal lineage (other)",
        "Glial lineage",
        "Progenitor",
    ]
    cn_order = [f"N{i}" for i in range(18)] + ["Neuronal lineage (other)", "Glial lineage", "Progenitor"]
    c1_order = [str(i) for i in range(27)]
    stage_order = ["Embryonic", "Postnatal", "Adult", "Unknown"]
    age_order = [
        "E9.5", "E10.5", "E12.5", "E13.5", "E14.5", "E15.5", "E17.5", "E18.5",
        "P5", "P7", "P10", "P14", "P16-18", "P19, P21", "P20", "P21", "P21, P23", "P24",
        "W7", "P60", "P180", "Adult",
    ]

    columns = {
        "neuron_subtype": dict_encode(neuron_subtype, preferred_order=ns_order),
        "new_lineage": dict_encode(new_lineage, preferred_order=lineage_order),
        "cluster_neuron": dict_encode(cluster_neuron, preferred_order=cn_order),
        "cluster1": dict_encode([clean_label(v) for v in raw_cols["cluster1"]], preferred_order=c1_order),
        "celltype": dict_encode([clean_label(v, "(Unannotated)") for v in raw_cols["celltype"]]),
        "maintype": dict_encode([clean_label(v, "(Unannotated)") for v in raw_cols["maintype"]]),
        "stage": dict_encode(stages, preferred_order=stage_order),
        "age": dict_encode(ages, preferred_order=age_order),
        "study": dict_encode([clean_label(v) for v in raw_cols["study"]]),
        "author": dict_encode(authors),
        "organ": dict_encode([clean_label(v) for v in raw_cols["organ"]]),
        "platform": dict_encode([clean_label(v) for v in raw_cols["platform"]]),
        "cellsorting_final": dict_encode([clean_label(v) for v in raw_cols["cellsorting_final"]]),
    }

    embeddings = read_flat_embeddings(
        main_path,
        {"umap": "X_umap", "umap_orig": "orig.X_umap"},
    )

    n_shards, shard_bytes = export_shards_banded("mouse_ens", csr, out_dir, CHUNK_SIZE, workers=workers)
    meta = {
        "id": "mouse_ens",
        "name": "Mouse ENS (Full Atlas)",
        "species": "mouse",
        "format": "ens2",
        "normalization": "CP10K + log1p (rescaled from normalized counts)",
        "description": "Integrated full mouse ENS atlas across 15 studies (E9.5 to adult) spanning glial, progenitor, and neuronal lineages, with 16 refined neuronal subtypes (ENC1–ENC12, neuroblasts) merged from neuronal subclustering.",
        "n_cells": len(obs_names),
        "genes": var_names,
        "columns": columns,
        "embeddings": embeddings,
        "embedding_labels": {"umap": "UMAP (BBKNN)", "umap_orig": "UMAP (Original)"},
        "celltype": "neuron_subtype",
        "sample": "study",
        "time": "stage",
        "group": "organ",
        "reduction": "umap",
        "n_layers": 1,
        "chunk": CHUNK_SIZE,
    }
    json_path = out_dir / "mouse_ens.json"
    json_bytes = json.dumps(meta, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    json_path.write_bytes(json_bytes)
    print(f"  Wrote {json_path.name}: {len(json_bytes) / 1e6:.2f} MB")

    return {
        "id": "mouse_ens",
        "name": "Mouse ENS (Full Atlas)",
        "species": "mouse",
        "n_cells": len(obs_names),
        "n_genes": len(var_names),
        "n_shards": n_shards,
        "shard_bytes": shard_bytes,
        "json_bytes": len(json_bytes),
        "default_celltype": "neuron_subtype",
        "studies": len(columns["study"]["labels"]),
        "summary": "15 studies · E9.5 to adult · Glial, Progenitor & 16 refined Neuronal subtypes (ENC1–ENC12, neuroblasts)",
        "genes": var_names,
    }


def load_existing_summary(out_dir: Path, ds_id: str, summary_text: str) -> dict:
    meta = json.loads((out_dir / f"{ds_id}.json").read_text(encoding="utf-8"))
    shards = sorted(out_dir.glob(f"{ds_id}-*.bin"))
    shard_bytes = sum(p.stat().st_size for p in shards)
    json_bytes = (out_dir / f"{ds_id}.json").stat().st_size
    return {
        "id": ds_id,
        "name": meta["name"],
        "species": meta["species"],
        "n_cells": meta["n_cells"],
        "n_genes": len(meta["genes"]),
        "n_shards": len(shards),
        "shard_bytes": shard_bytes,
        "json_bytes": json_bytes,
        "default_celltype": meta["celltype"],
        "studies": len(meta["columns"][meta["sample"]]["labels"]),
        "summary": summary_text,
        "genes": meta["genes"],
    }


def build_orthologs(
    rpt_path: Path,
    human_genes: set[str],
    mouse_genes: set[str],
    out_dir: Path,
) -> dict:
    print("\n[Orthologs] Building 1:1 human-mouse orthology table ...")
    groups: dict[str, dict[str, set[str]]] = {}
    with open(rpt_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            key = row["DB Class Key"]
            tax = row["NCBI Taxon ID"].strip()
            sym = row["Symbol"].strip()
            if not sym:
                continue
            g = groups.setdefault(key, {"9606": set(), "10090": set()})
            if tax in g:
                g[tax].add(sym)

    h2m: dict[str, str] = {}
    m2h: dict[str, str] = {}
    for g in groups.values():
        if len(g["9606"]) == 1 and len(g["10090"]) == 1:
            hs = next(iter(g["9606"]))
            ms = next(iter(g["10090"]))
            if hs in human_genes and ms in mouse_genes:
                if hs not in h2m and ms not in m2h:
                    h2m[hs] = ms
                    m2h[ms] = hs

    added_curated = 0
    for ms, hs in CURATED_M2H.items():
        if ms in mouse_genes and hs in human_genes:
            if ms not in m2h and hs not in h2m:
                m2h[ms] = hs
                h2m[hs] = ms
                added_curated += 1

    payload = {
        "source": "MGI HOM_MouseHumanSequence.rpt (strict 1:1) + curated ENS orthologs",
        "n_pairs": len(h2m),
        "h2m": dict(sorted(h2m.items())),
        "m2h": dict(sorted(m2h.items())),
    }
    out_path = out_dir / "orthologs.json"
    raw = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    out_path.write_bytes(raw)
    print(
        f"  Wrote {out_path.name}: {len(h2m):,} strict 1:1 pairs "
        f"(+{added_curated} curated ENS pairs), {len(raw) / 1e3:.1f} KB"
    )
    return {"n_pairs": len(h2m), "bytes": len(raw)}


def main():
    parser = argparse.ArgumentParser(description="Compile ENS-Atlas v2 web assets.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/home/lfliuhku/projects/Integration/ENS-Atlas/data"),
    )
    parser.add_argument(
        "--ortholog-rpt",
        type=Path,
        default=Path(
            "/home/lfliuhku/.gemini/antigravity/brain/a404b0ea-6c65-4fb8-a082-9956cd29e1a2/scratch/HOM_MouseHumanSequence.rpt"
        ),
    )
    parser.add_argument(
        "--only",
        nargs="+",
        choices=["human_invivo", "human_invitro", "mouse_ens"],
        default=None,
        help="Rebuild only the specified dataset(s), reusing existing compiled shards for others.",
    )
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()

    t_start = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    targets = set(args.only) if args.only else {"human_invivo", "human_invitro", "mouse_ens"}

    # Clean stale legacy mouse_neuronal files if present
    for stale in args.out_dir.glob("mouse_neuronal*"):
        if stale.is_file():
            stale.unlink()
    for ds_id in targets:
        for old in args.out_dir.glob(f"{ds_id}*"):
            if old.is_file():
                old.unlink()

    if "human_invivo" in targets:
        d_vivo = build_human_invivo(args.out_dir, args.workers)
    else:
        d_vivo = load_existing_summary(
            args.out_dir,
            "human_invivo",
            "6 studies · 1st trimester to adult · 11 cell types + 14 refined neuronal subtypes",
        )

    if "human_invitro" in targets:
        d_vitro = build_human_invitro(args.out_dir, args.workers)
    else:
        d_vitro = load_existing_summary(
            args.out_dir,
            "human_invitro",
            "4 studies · D4–D42 hPSC/ganglioid & primary neurospheres · 8 cell types + 13 refined neuronal subtypes",
        )

    if "mouse_ens" in targets:
        d_mouse = build_mouse_ens(args.out_dir, args.workers)
    else:
        d_mouse = load_existing_summary(
            args.out_dir,
            "mouse_ens",
            "15 studies · E9.5 to adult · Glial, Progenitor & 16 refined Neuronal subtypes (ENC1–ENC12, neuroblasts)",
        )

    human_genes = set(d_vivo["genes"]) | set(d_vitro["genes"])
    mouse_genes = set(d_mouse["genes"])
    ortho_info = build_orthologs(args.ortholog_rpt, human_genes, mouse_genes, args.out_dir)

    datasets_manifest = []
    total_cells = 0
    total_bytes = ortho_info["bytes"]
    for d in (d_vivo, d_vitro, d_mouse):
        total_cells += d["n_cells"]
        total_bytes += d["shard_bytes"] + d["json_bytes"]
        datasets_manifest.append(
            {
                "id": d["id"],
                "name": d["name"],
                "species": d["species"],
                "n_cells": d["n_cells"],
                "n_genes": d["n_genes"],
                "default_celltype": d["default_celltype"],
                "studies": d["studies"],
                "summary": d["summary"],
            }
        )

    manifest = {
        "title": "ENS-Atlas",
        "subtitle": (
            f"Enteric Nervous System Single-Cell Explorer · "
            f"{total_cells:,} cells across Human In Vivo, Human In Vitro, and Mouse Full ENS Atlases"
        ),
        "version": "2.1",
        "normalization": "CP10K + log1p",
        "orthologs": "orthologs.json",
        "ortholog_pairs": ortho_info["n_pairs"],
        "datasets": datasets_manifest,
    }
    manifest_path = args.out_dir / "manifest.json"
    manifest_bytes = json.dumps(manifest, indent=2, ensure_ascii=False).encode("utf-8")
    manifest_path.write_bytes(manifest_bytes)
    total_bytes += len(manifest_bytes)

    print("\n" + "=" * 72)
    print(f"DONE in {time.time() - t_start:.1f}s")
    print(f"Total cells: {total_cells:,}")
    print(f"Total data/ size: {total_bytes / 1e6:.2f} MB")
    for d in (d_vivo, d_vitro, d_mouse):
        print(
            f"  - {d['id']:15s}: {d['n_cells']:7,} cells x {d['n_genes']:5,} genes | "
            f"{d['n_shards']:3d} shards ({d['shard_bytes']/1e6:6.2f} MB) + json ({d['json_bytes']/1e6:4.2f} MB)"
        )
    print("=" * 72)


if __name__ == "__main__":
    main()
