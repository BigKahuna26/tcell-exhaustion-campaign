"""Shared helpers for the benchmark fetch/build scripts (tcell-exhaustion-campaign/benchmarks/fetch).

Pure Python: requests, numpy, scipy, pandas, anndata, rdata (>=1.1). No R needed.

* download(url, dest, md5=...)  - download with pinned md5 verification (re-uses a verified copy)
* read_rds_tree(path)           - parse an R .rds (any nesting of gzip/xz/bz2 layers, as GEO
                                  serves them) into rdata's RObject tree, streaming from disk.
                                  Patches two gaps in rdata 1.1.0: R long vectors (length > 2^31-1)
                                  and very large dense arrays (e.g. Seurat scale.data), which are
                                  skipped with a seek and reported back to the caller.
* dgc_to_csr / seurat_*         - extract counts, data, meta.data, reductions from dgCMatrix and
                                  Seurat v3/v4 (Assay) or v5 (Assay5) objects.
"""
from __future__ import annotations

import bz2
import gzip
import hashlib
import json
import lzma
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

# ----------------------------------------------------------------------------- download

def file_md5(path, bs=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while (b := f.read(bs)):
            h.update(b)
    return h.hexdigest()


def download(url: str, dest: Path, md5: str | None = None, retries: int = 3) -> Path:
    """Download url to dest unless an md5-verified copy exists. Raises on md5 mismatch."""
    import requests
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and md5 and file_md5(dest) == md5:
        print(f"[ok]   {dest.name} present, md5 verified")
        return dest
    for attempt in range(1, retries + 1):
        try:
            t = time.time()
            with requests.get(url, stream=True, timeout=120) as r:
                r.raise_for_status()
                tmp = dest.with_suffix(dest.suffix + ".part")
                with open(tmp, "wb") as f:
                    # raw stream, no transport decoding: keeps the bytes exactly as served
                    for chunk in r.raw.stream(1 << 22, decode_content=False):
                        f.write(chunk)
            os.replace(tmp, dest)
            got = file_md5(dest)
            if md5 and got != md5:
                raise IOError(f"md5 mismatch for {dest.name}: got {got}, expected {md5}")
            print(f"[get]  {dest.name} {dest.stat().st_size:,} B md5 {got} ({time.time()-t:.0f}s)")
            return dest
        except Exception as e:  # noqa: BLE001
            print(f"[warn] attempt {attempt} failed for {url}: {e}", file=sys.stderr)
            if attempt == retries:
                raise
            time.sleep(5 * attempt)
    return dest


# ----------------------------------------------------------------------------- rds parsing

SKIPPED_ARRAYS: list[tuple[str, int]] = []
SKIP_ELEMENTS = int(os.environ.get("RDS_SKIP_ELEMENTS", 400_000_000))


def _patch_rdata():
    from rdata.parser import _parser

    if getattr(_parser.Parser, "_bench_patched", False):
        return

    def _read_len(self):
        n = self.parse_int()
        if n == -1:  # R long vector: two further ints, upper and lower 32 bits
            hi = self.parse_int() & 0xFFFFFFFF
            lo = self.parse_int() & 0xFFFFFFFF
            n = (hi << 32) | lo
        return n

    def _parse_array(self, dtype):
        n = _read_len(self)
        dt = np.dtype(dtype)
        if n > SKIP_ELEMENTS:
            off = self.file.tell()
            self.file.seek(n * dt.itemsize, 1)
            SKIPPED_ARRAYS.append((dt.name, n, off))
            return np.zeros(0, dtype=dt)
        return self._parse_array_values(dtype, n)

    def _parse_vector_value(self, reference_list, bytecode_rep_list=None):
        n = _read_len(self)
        return [self.parse_R_object(reference_list, bytecode_rep_list) for _ in range(n)]

    _parser.Parser._parse_array = _parse_array
    _parser.Parser._parse_vector_value = _parse_vector_value
    _parser.Parser._bench_patched = True


def _decompress_layers(src: Path, workdir: Path) -> Path:
    """Strip gzip/xz/bzip2 layers by streaming to disk until the XDR header 'X\\n' appears."""
    cur, k = Path(src), 0
    openers = {b"\x1f\x8b": gzip.open, b"\xfd7": lzma.open, b"BZ": bz2.open}
    while True:
        with open(cur, "rb") as f:
            magic = f.read(2)
        if magic == b"X\n":
            return cur
        if magic not in openers:
            raise ValueError(f"{cur}: unsupported rds header {magic!r} (ASCII/binary rds not handled)")
        k += 1
        out = Path(workdir) / f"{Path(src).name}.layer{k}"
        with openers[magic](cur, "rb") as fi, open(out, "wb") as fo:
            shutil.copyfileobj(fi, fo, 1 << 24)
        if cur != Path(src):
            cur.unlink()
        cur = out


def read_rds_tree(path, workdir=None, keep_xdr=False):
    """Return (root RObject, skipped arrays [(dtype, length, byte offset in the XDR stream)]).

    With keep_xdr=True the decompressed XDR file is kept and its path is returned as a third
    value, so skipped arrays can be streamed with stream_dense_to_csr().
    """
    from rdata.parser._parser import DEFAULT_ALTREP_MAP
    from rdata.parser._xdr import ParserXDR

    _patch_rdata()
    SKIPPED_ARRAYS.clear()
    workdir = Path(workdir or Path(path).parent)
    workdir.mkdir(parents=True, exist_ok=True)
    xdr = _decompress_layers(Path(path), workdir)
    f = open(xdr, "rb")
    assert f.read(2) == b"X\n"
    p = ParserXDR(memoryview(b""), expand_altrep=True, altrep_constructor_dict=DEFAULT_ALTREP_MAP)
    p.file = f
    data = p.parse_all()
    f.close()
    if keep_xdr:
        return data.object, list(SKIPPED_ARRAYS), xdr
    if xdr != Path(path):
        xdr.unlink()
    return data.object, list(SKIPPED_ARRAYS)


def stream_dense_to_csr(xdr_path, offset, nrow, ncol, dtype="float64", chunk_cols=2000):
    """Stream an R column-major dense matrix (nrow x ncol) stored at `offset` in an XDR file
    and return it transposed as CSR (ncol x nrow), float32. Memory ~ chunk_cols*nrow*8 bytes."""
    dt = np.dtype(dtype).newbyteorder(">")
    indptr = [0]
    idx_parts, val_parts = [], []
    nnz = 0
    with open(xdr_path, "rb") as f:
        f.seek(offset)
        for c0 in range(0, ncol, chunk_cols):
            k = min(chunk_cols, ncol - c0)
            buf = f.read(k * nrow * dt.itemsize)
            block = np.frombuffer(buf, dtype=dt).reshape(k, nrow)  # each row = one R column
            r, c = np.nonzero(block)
            vals = block[r, c].astype(np.float32)
            counts = np.bincount(r, minlength=k)
            indptr.extend((nnz + np.cumsum(counts)).tolist())
            nnz += len(c)
            idx_parts.append(c.astype(np.int32))
            val_parts.append(vals)
    return sp.csr_matrix((np.concatenate(val_parts), np.concatenate(idx_parts), np.asarray(indptr, dtype=np.int64)),
                         shape=(ncol, nrow))


def dframe_to_pandas(dframe) -> pd.DataFrame:
    """S4Vectors DFrame (e.g. SingleCellExperiment colData) -> pandas DataFrame."""
    T = _T()
    cols = {}
    for k, v in named_list(slot(dframe, "listData")).items():
        if v.info.type == T.STR:
            cols[k] = rstr(v)
        elif v.info.type in (T.INT, T.REAL, T.LGL):
            if rclass(v) == ["factor"]:
                cols[k] = convert(v)
            else:
                cols[k] = np.asarray(v.value)
        else:
            cols[k] = convert(v)
    rn = slot(dframe, "rownames")
    idx = rstr(rn) if rn is not None and rn.info.type == T.STR else None
    return pd.DataFrame(cols, index=idx)


def read_rds_dataframe(path, workdir=None):
    """Read an .rds holding a plain data.frame -> pandas DataFrame (string index)."""
    obj, _ = read_rds_tree(path, workdir)
    df = convert(obj)
    df.index = df.index.astype(str)
    return df


# ----------------------------------------------------------------------------- RObject helpers

def _T():
    from rdata.parser import RObjectType
    return RObjectType


def deref(o):
    T = _T()
    while o is not None and hasattr(o, "info") and o.info.type == T.REF:
        o = o.referenced_object
    return o


def _symname(tag):
    tag = deref(tag)
    v = deref(tag.value) if hasattr(tag.value, "info") else tag.value
    if hasattr(v, "value"):
        v = v.value
    return v.decode() if isinstance(v, (bytes, bytearray)) else str(v)


def attrs(o) -> dict:
    T = _T()
    o = deref(o)
    out, a = {}, deref(o.attributes) if o.attributes is not None else None
    while a is not None and a.info.type == T.LIST:
        out[_symname(a.tag) if a.tag is not None else None] = deref(a.value[0])
        a = deref(a.value[1])
        if a is not None and a.info.type == T.NILVALUE:
            break
    return out


def rstr(o):
    T = _T()
    o = deref(o)
    if o.info.type == T.STR:
        return [None if deref(x).value is None else deref(x).value.decode("utf-8", "replace") for x in o.value]
    if o.info.type == T.CHAR:
        return o.value.decode("utf-8", "replace")
    if o.info.type == T.NILVALUE:
        return []
    raise TypeError(f"not a string vector: {o.info.type}")


def rclass(o):
    a = attrs(o)
    return rstr(a["class"]) if "class" in a else []


def named_list(o) -> dict:
    """R named list (VEC with names attribute) -> dict of RObjects."""
    o = deref(o)
    if o is None:
        return {}
    a = attrs(o)
    if "names" not in a:
        return {}
    return dict(zip(rstr(a["names"]), [deref(v) for v in o.value]))


def slot(o, name):
    return attrs(o).get(name)


def convert(o):
    """Convert a plain R object (data.frame, factor, vector) with rdata's default converter."""
    from rdata.conversion import SimpleConverter
    return SimpleConverter().convert(deref(o))


def dimnames(o):
    dn = slot(o, "Dimnames")
    if dn is None:
        return None, None
    T = _T()
    vals = [deref(v) for v in dn.value]
    return tuple(None if v.info.type == T.NILVALUE else rstr(v) for v in vals)


def dgc_to_csr(o):
    """dgCMatrix (genes x cells) -> (scipy CSR cells x genes, cell names, gene names)."""
    cls = rclass(o)
    assert cls and cls[0] == "dgCMatrix", f"expected dgCMatrix, got {cls}"
    i = np.asarray(slot(o, "i").value, dtype=np.int32)
    p = np.asarray(slot(o, "p").value, dtype=np.int64)
    x = np.asarray(slot(o, "x").value, dtype=np.float32)
    nr, nc = [int(v) for v in slot(o, "Dim").value]
    if len(x) != len(i) or p[-1] != len(i):
        raise ValueError(f"dgCMatrix x/i/p inconsistent ({len(x)}, {len(i)}, {p[-1]}): array skipped?")
    m = sp.csc_matrix((x, i, p), shape=(nr, nc))
    genes, cells = dimnames(o)
    return m.T.tocsr(), cells, genes


def dense_matrix(o):
    """R numeric/logical matrix -> (ndarray rows x cols, rownames, colnames)."""
    o = deref(o)
    v = np.asarray(o.value)
    d = [int(z) for z in slot(o, "dim").value]
    arr = v.reshape(d[1], d[0]).T  # R is column-major
    dn = slot(o, "dimnames")
    rn = cn = None
    if dn is not None:
        T = _T()
        vals = [deref(z) for z in dn.value]
        rn = None if vals[0].info.type == T.NILVALUE else rstr(vals[0])
        cn = None if vals[1].info.type == T.NILVALUE else rstr(vals[1])
    return arr, rn, cn


def seurat_summary(obj) -> dict:
    a = attrs(obj)
    ver = None
    if "version" in a:
        try:
            ver = ".".join(str(int(x)) for x in deref(deref(a["version"]).value[0]).value)
        except Exception:  # noqa: BLE001
            ver = None
    assays = named_list(a["assays"])
    misc = named_list(a.get("misc")) if a.get("misc") is not None else {}
    misc_proj = None
    if "projecTILs" in misc:
        try:
            misc_proj = rstr(misc["projecTILs"])
        except TypeError:
            misc_proj = None
    return {"class": rclass(obj), "seurat_version": ver, "assays": {k: rclass(v) for k, v in assays.items()},
            "active_assay": rstr(a["active.assay"])[0], "reductions": list(named_list(a["reductions"]).keys()),
            "misc_keys": list(misc.keys()), "misc_projecTILs": misc_proj}


def seurat_metadata(obj) -> pd.DataFrame:
    md = convert(slot(obj, "meta.data"))
    md.index = md.index.astype(str)
    return md


def _logmap_names(lm, col):
    arr, rn, cn = dense_matrix(lm)
    j = cn.index(col) if cn and col in cn else 0
    return [n for n, keep in zip(rn, arr[:, j]) if keep]


def seurat_assay_matrix(obj, assay_name=None, which="counts"):
    """Return (CSR cells x genes, cells, genes) for 'counts' or 'data' of an assay, or None."""
    a = attrs(obj)
    assays = named_list(a["assays"])
    assay_name = assay_name or rstr(a["active.assay"])[0]
    assay = assays[assay_name]
    cls = rclass(assay)[0]
    if cls == "Assay5":
        layers = named_list(slot(assay, "layers"))
        if which not in layers or rclass(layers[which])[0] != "dgCMatrix":
            return None
        m, _, _ = dgc_to_csr(layers[which])
        cells = _logmap_names(slot(assay, "cells"), which)
        genes = _logmap_names(slot(assay, "features"), which)
        return m, cells, genes
    m = slot(assay, which)
    if m is None or not rclass(m) or rclass(m)[0] != "dgCMatrix" or int(slot(m, "Dim").value[0]) == 0:
        return None
    return dgc_to_csr(m)


def seurat_var_features(obj, assay_name=None):
    a = attrs(obj)
    assay = named_list(a["assays"])[assay_name or rstr(a["active.assay"])[0]]
    vf = slot(assay, "var.features")
    try:
        return rstr(vf) if vf is not None else []
    except TypeError:
        return []


def seurat_reductions(obj) -> dict:
    out = {}
    for name, red in named_list(slot(obj, "reductions")).items():
        emb = slot(red, "cell.embeddings")
        if emb is None:
            continue
        out[name] = dense_matrix(emb)
    return out


def write_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, default=str))


MARKERS = ["SELL", "CCR7", "IL7R", "TCF7", "PDCD1", "HAVCR2", "ENTPD1", "TOX", "CXCL13"]


def marker_detection(X, genes, labels, dataset, label_column, markers=MARKERS):
    """Fraction of cells with >=1 count of each marker, per label. X: cells x genes counts (CSR)."""
    genes = list(genes)
    gi = {g: genes.index(g) for g in markers if g in genes}
    lab = pd.Series(np.asarray(labels), dtype="object").fillna("NA").astype(str).values
    sub = X[:, [gi[g] for g in gi]]
    det = (sub > 0).astype(np.float32)
    rows = []
    for L in sorted(set(lab)):
        idx = np.where(lab == L)[0]
        fr = np.asarray(det[idx].mean(axis=0)).ravel()
        row = {"dataset": dataset, "label_column": label_column, "label": L, "n_cells": len(idx)}
        for g in markers:
            row[f"{g}_frac_detected"] = round(float(fr[list(gi).index(g)]), 4) if g in gi else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- output

STANDARD_OBS = ["dataset", "donor_id", "sample_id", "tissue", "cancer_type", "author_label"]


def clean_obs(df: pd.DataFrame) -> pd.DataFrame:
    """Make obs h5ad-safe: string-like columns -> categorical, column names -> str."""
    df = df.copy()
    df.columns = [str(c) for c in df.columns]
    for c in df.columns:
        s = df[c]
        if pd.api.types.is_string_dtype(s) or s.dtype == object:
            df[c] = pd.Categorical(s.astype(object).where(s.notna(), None))
        elif pd.api.types.is_bool_dtype(s):
            df[c] = s.astype(bool)
    df.index = df.index.astype(str)
    return df


def unique_var_names(genes):
    genes = pd.Index([str(g) for g in genes])
    n_dup = int(genes.duplicated().sum())
    if n_dup:
        genes = pd.Index(pd.Series(genes).where(~genes.duplicated(),
                                                 genes + "-dup" + pd.Series(genes).groupby(genes).cumcount().astype(str)))
    return genes, n_dup


def label_counts(series):
    return {str(k): int(v) for k, v in pd.Series(series).astype(object).fillna("NA").value_counts().items()}


def content_md5(X, obs_names, var_names, labels=None) -> str:
    """Deterministic checksum of the staged content (independent of h5ad container bytes/timestamps):
    CSR indptr (int64), indices (int32), data (float32), cell ids, gene ids, primary label column."""
    X = X.tocsr()
    X.sort_indices()
    h = hashlib.md5()
    h.update(np.asarray(X.indptr, dtype=np.int64).tobytes())
    h.update(np.asarray(X.indices, dtype=np.int32).tobytes())
    h.update(np.asarray(X.data, dtype=np.float32).tobytes())
    h.update("\n".join(map(str, obs_names)).encode())
    h.update("\n".join(map(str, var_names)).encode())
    if labels is not None:
        h.update("\n".join(pd.Series(labels, dtype="object").fillna("NA").astype(str)).encode())
    return h.hexdigest()


def write_outputs(adata, out_dir: Path, stem: str, report: dict, label_columns: list[str]):
    """Write <stem>.h5ad, <stem>_build_report.json and <stem>_marker_detection.csv."""
    import anndata as ad  # noqa: F401
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    is_int = bool(np.all(X.data == np.round(X.data))) if X.nnz else True
    report.update({
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "nnz": int(X.nnz),
        "X_is_integer_counts": is_int,
        "n_donors": int(adata.obs["donor_id"].nunique()) if "donor_id" in adata.obs else None,
        "n_samples": int(adata.obs["sample_id"].nunique()) if "sample_id" in adata.obs else None,
        "label_counts": {c: label_counts(adata.obs[c]) for c in label_columns if c in adata.obs},
        "content_md5": content_md5(X, adata.obs_names, adata.var_names,
                                   adata.obs[label_columns[0]].values if label_columns else None),
        "content_md5_definition": "md5(CSR indptr int64 | indices int32 | data float32 | cell ids | gene ids | "
                                  f"{label_columns[0] if label_columns else ''})",
        "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    })
    adata.uns["benchmark_provenance"] = json.dumps(report, default=str)
    h5 = out_dir / f"{stem}.h5ad"
    adata.write_h5ad(h5, compression="gzip")
    report["output_h5ad"] = {"file": h5.name, "bytes": h5.stat().st_size, "md5": file_md5(h5)}
    md = [marker_detection(X, adata.var_names, adata.obs[c].values, report.get("dataset", stem), c)
          for c in label_columns if c in adata.obs]
    if md:
        pd.concat(md).to_csv(out_dir / f"{stem}_marker_detection.csv", index=False)
    write_json(report, out_dir / f"{stem}_build_report.json")
    print(f"[done] {h5} {adata.n_obs:,} cells x {adata.n_vars:,} genes; md5 {report['output_h5ad']['md5']}")
    return report


def cli(description):
    import argparse
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--raw", default="raw", help="download cache directory (created)")
    ap.add_argument("--out", default="benchmarks", help="output directory; files go to <out>/<accession>/")
    ap.add_argument("--work", default=None, help="scratch directory for decompressed rds (default: --raw)")
    return ap.parse_args()
