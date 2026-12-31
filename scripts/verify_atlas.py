#!/usr/bin/env python3
"""End-to-end verification of compiled ENS-Atlas v2 data shards & metadata."""

import gzip
import json
import os
import struct
from pathlib import Path

import h5py
import numpy as np
import scipy.sparse as sp

ATLAS_DIR = Path("/home/lfliuhku/projects/Integration/ENS-Atlas")
DATA_DIR = ATLAS_DIR / "data"

SOURCES = {
    "human_invivo": (
        "/home/lfliuhku/projects/Integration/1_human_ens/vivo/codex_work/runs/ENS_20261230_S4_BBKNN/merged_adata_ENS_S4_bbknn.h5ad",
        "layers/counts",
        ["PHOX2B", "RET", "NOS1", "VIP", "CHAT", "TAC3", "TUBB", "SOX10", "S100B", "ELAVL4", "ASCL1", "BNC2", "ETV1", "CALB1", "PENK"],
    ),
    "human_invitro": (
        "/home/lfliuhku/projects/Integration/1_human_ens/invitro/codex_work/bbknnfolder/results/merged_adata_invitro_ENS_bbknn.h5ad",
        "layers/counts",
        ["PHOX2B", "RET", "NOS1", "VIP", "CHAT", "TAC3", "TUBB", "SOX10", "ELAVL4", "ASCL1", "GAD2", "SLC17A6", "DCX", "MKI67", "RFX4"],
    ),
    "mouse_ens": (
        "/home/lfliuhku/projects/Integration/BBKNN/merged_adata_processed2.h5ad",
        "X_expm1_renorm",
        ["Phox2b", "Ret", "Nos1", "Vip", "Chat", "Tac2", "Tubb5", "Sox10", "S100b", "Plp1", "Elavl4", "Ascl1", "Bnc2", "Etv1", "Calb1"],
    ),
}


def decode_ens2_gene(shard_bytes: bytes, local_idx: int, n_cells: int) -> np.ndarray:
    raw = gzip.decompress(shard_bytes)
    assert raw[:4] == b"ENS2", f"Bad magic: {raw[:4]!r}"
    count = struct.unpack_from("<H", raw, 4)[0]
    assert 0 <= local_idx < count
    start, end = struct.unpack_from("<II", raw, 6 + 4 * local_idx)
    mask, nnz, vmax = struct.unpack_from("<HIf", raw, start)
    pos = start + 10
    values = np.zeros(n_cells, dtype=np.float32) if (mask & 1) else np.full(n_cells, np.nan, dtype=np.float32)
    if nnz > 0:
        row_idx = np.empty(nnz, dtype=np.uint32)
        acc = 0
        for j in range(nnz):
            delta = 0
            shift = 0
            while True:
                b = raw[pos]
                pos += 1
                delta |= (b & 0x7F) << shift
                if not (b & 0x80):
                    break
                shift += 7
            acc += delta
            row_idx[j] = acc
        assert pos + nnz == end, f"Record size mismatch: {pos + nnz} != {end}"
        qvals = np.frombuffer(raw, dtype=np.uint8, count=nnz, offset=pos)
        values[row_idx] = qvals.astype(np.float32) * np.float32(vmax / 255.0)
    else:
        assert pos == end
    return values


def load_reference_columns(path: str, source: str, target_indices: list[int]) -> tuple[dict[int, np.ndarray], list[str]]:
    """Stream selected gene columns in row chunks to verify even 100k+ cell datasets with low RAM."""
    with h5py.File(path, "r") as f:
        var = f["var"]
        vidx = var.attrs.get("_index", "_index")
        if isinstance(vidx, bytes):
            vidx = vidx.decode()
        genes = [x.decode("utf-8", "replace") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in var[vidx][:]]
        grp = f["layers"]["counts"] if source == "layers/counts" else f["X"]
        n_obs, n_vars = (int(x) for x in grp.attrs["shape"])
        indptr = grp["indptr"][:].astype(np.int64)

        gmap = np.full(n_vars, -1, dtype=np.int32)
        for pos_i, gi in enumerate(target_indices):
            gmap[gi] = pos_i
        out = np.zeros((len(target_indices), n_obs), dtype=np.float32)

        step = 10000
        for r0 in range(0, n_obs, step):
            r1 = min(r0 + step, n_obs)
            p0, p1 = int(indptr[r0]), int(indptr[r1])
            idx_c = grp["indices"][p0:p1]
            dat_c = grp["data"][p0:p1].astype(np.float64)
            if source == "X_expm1_renorm":
                np.expm1(dat_c, out=dat_c)
            local_ptr = indptr[r0 : r1 + 1] - p0
            rnnz = np.diff(local_ptr)
            rs = np.zeros(r1 - r0, dtype=np.float64)
            nonempty = rnnz > 0
            if nonempty.any():
                rs[nonempty] = np.add.reduceat(dat_c, local_ptr[:-1][nonempty])
            scale = np.where(rs > 0, 1e4 / rs, 0.0)
            mapped = gmap[idx_c]
            keep = mapped >= 0
            if keep.any():
                row_ids = np.repeat(np.arange(r0, r1, dtype=np.int64), rnnz)
                k_rows = row_ids[keep]
                k_cols = mapped[keep]
                k_vals = np.log1p(dat_c[keep] * scale[k_rows - r0]).astype(np.float32)
                out[k_cols, k_rows] = k_vals

    return {gi: out[pos_i] for pos_i, gi in enumerate(target_indices)}, genes


def main():
    total_site_bytes = 0
    max_file = ("", 0)
    file_count = 0
    for root, _, files in os.walk(ATLAS_DIR):
        if ".git" in Path(root).parts:
            continue
        for fn in files:
            p = Path(root) / fn
            sz = p.stat().st_size
            total_site_bytes += sz
            file_count += 1
            if sz > max_file[1]:
                max_file = (str(p.relative_to(ATLAS_DIR)), sz)
    print(f"Total site size: {total_site_bytes / 1e6:.2f} MB across {file_count} files")
    print(f"Largest single file: {max_file[0]} ({max_file[1] / 1e6:.2f} MB)")
    assert total_site_bytes < 950_000_000, f"Site too close to GitHub Pages 1 GB limit: {total_site_bytes/1e6:.1f} MB"
    assert max_file[1] < 50_000_000, f"Single file too large: {max_file}"

    manifest = json.loads((DATA_DIR / "manifest.json").read_text(encoding="utf-8"))
    orthos = json.loads((DATA_DIR / "orthologs.json").read_text(encoding="utf-8"))
    print(f"Manifest datasets: {[d['id'] for d in manifest['datasets']]}")
    print(f"Ortholog pairs: {orthos['n_pairs']:,}")
    for h, m in [("TAC3", "Tac2"), ("TUBB", "Tubb5"), ("PHOX2B", "Phox2b"), ("NOS1", "Nos1"), ("VIP", "Vip"), ("RET", "Ret"), ("CHAT", "Chat"), ("S100B", "S100b"), ("PLP1", "Plp1")]:
        assert orthos["h2m"].get(h) == m, f"Expected {h} -> {m}, got {orthos['h2m'].get(h)}"
        assert orthos["m2h"].get(m) == h, f"Expected {m} -> {h}, got {orthos['m2h'].get(m)}"
    print("Key ENS 1:1 ortholog assertions PASSED.")

    rng = np.random.default_rng(42)
    for ds_id, (h5_path, source, marker_genes) in SOURCES.items():
        print("\n" + "=" * 70)
        print(f"Verifying {ds_id} ...")
        meta = json.loads((DATA_DIR / f"{ds_id}.json").read_text(encoding="utf-8"))
        n_cells = meta["n_cells"]
        n_genes = len(meta["genes"])
        chunk = meta["chunk"]
        n_shards = (n_genes + chunk - 1) // chunk

        for col_name, col_obj in meta["columns"].items():
            assert len(col_obj["codes"]) == n_cells, f"{ds_id}.{col_name} length mismatch"
            assert min(col_obj["codes"]) >= 0 and max(col_obj["codes"]) < len(col_obj["labels"])
            for lbl in col_obj["labels"]:
                assert lbl.lower() != "nan", f"Raw 'nan' found in {ds_id}.{col_name}"
        for emb_name, coords in meta["embeddings"].items():
            assert len(coords) == 2 * n_cells, f"{ds_id}.{emb_name} length mismatch"
            assert np.all(np.isfinite(np.asarray(coords, dtype=np.float64)))

        for s_idx in range(n_shards):
            assert (DATA_DIR / f"{ds_id}-{s_idx}.bin").exists(), f"Missing shard {ds_id}-{s_idx}.bin"
        for s_idx in {0, n_shards // 2, n_shards - 1}:
            raw = gzip.decompress((DATA_DIR / f"{ds_id}-{s_idx}.bin").read_bytes())
            assert raw[:4] == b"ENS2"
            cnt = struct.unpack_from("<H", raw, 4)[0]
            offs = struct.unpack_from(f"<{cnt + 1}I", raw, 6)
            assert offs[-1] == len(raw)

        gene_to_idx = {g: i for i, g in enumerate(meta["genes"])}
        test_indices = sorted(set([gene_to_idx[g] for g in marker_genes if g in gene_to_idx] + rng.choice(n_genes, size=20, replace=False).tolist()))
        ref_cols, ref_genes = load_reference_columns(h5_path, source, test_indices)
        assert ref_genes == meta["genes"], f"Gene order mismatch in {ds_id}"

        max_rel_err = 0.0
        max_mean_rel_err = 0.0
        over_65k_verified = False
        for gi in test_indices:
            ref = ref_cols[gi]
            dec = decode_ens2_gene((DATA_DIR / f"{ds_id}-{gi // chunk}.bin").read_bytes(), gi % chunk, n_cells)
            assert np.array_equal(ref > 0, dec > 0), f"Nonzero mask mismatch for {ds_id} gene {ref_genes[gi]}"
            if n_cells > 65535 and (ref[65536:] > 0).any():
                over_65k_verified = True
            vmax = float(ref.max())
            if vmax > 0:
                rel_err = float(np.abs(ref - dec).max()) / vmax
                max_rel_err = max(max_rel_err, rel_err)
                assert rel_err <= (1.0 / 255.0 + 1e-5), f"Quantization error too high for {ref_genes[gi]}: {rel_err}"
                mid_mask = ref >= (vmax / 510.0)
                if mid_mask.any():
                    mid_rel = float(np.abs(ref[mid_mask] - dec[mid_mask]).max()) / vmax
                    assert mid_rel <= (0.5 / 255.0 + 1e-5), f"Half-LSB error too high for {ref_genes[gi]}: {mid_rel}"
                ref_mean = float(np.expm1(ref).mean())
                dec_mean = float(np.expm1(dec).mean())
                if ref_mean > 1e-6:
                    max_mean_rel_err = max(max_mean_rel_err, abs(ref_mean - dec_mean) / ref_mean)
        extra = " | >65,535 uint32 indices verified!" if over_65k_verified else ""
        print(
            f"  PASSED {len(test_indices)} genes round-trip | "
            f"exact % expressing diff = 0.000% | "
            f"max val rel err = {max_rel_err*100:.3f}% | "
            f"max expm1-mean rel err = {max_mean_rel_err*100:.3f}%{extra}"
        )

    print("\nALL VERIFICATIONS PASSED!")


if __name__ == "__main__":
    main()
