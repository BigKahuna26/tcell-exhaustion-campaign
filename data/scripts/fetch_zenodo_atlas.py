"""Fetch the Januszyk et al. 2026 TME atlas deposit (Zenodo 10.5281/zenodo.23029384).
Parallel, resumable, md5-verified against the Zenodo record. Human files + small mouse files.
Usage: python fetch_zenodo_atlas.py <outdir> [n_threads] [human|mouse_big|all]"""
import sys, os, json, hashlib, time, requests
from concurrent.futures import ThreadPoolExecutor, as_completed
OUT = sys.argv[1]; NT = int(sys.argv[2]) if len(sys.argv) > 2 else 6
os.makedirs(OUT, exist_ok=True)
rec = requests.get("https://zenodo.org/api/records/23029384", timeout=60).json()
MOUSE_BIG = {"tme_atlas_mouse_counts.h5.xz", "tme_atlas_mouse_harmony.full.csv.gz"}
MODE = sys.argv[3] if len(sys.argv) > 3 else "human"   # human | mouse_big | all
if MODE == "human":       files = [f for f in rec["files"] if f["key"] not in MOUSE_BIG]
elif MODE == "mouse_big": files = [f for f in rec["files"] if f["key"] in MOUSE_BIG]
else:                     files = list(rec["files"])
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
def get(f):
    key, want = f["key"], f["checksum"].split(":")[1]
    dest = os.path.join(OUT, key)
    if os.path.exists(dest) and os.path.getsize(dest) == f["size"] and md5(dest) == want:
        return key, "cached", f["size"]
    for attempt in range(5):
        try:
            tmp = dest + ".part_dl"
            with requests.get(f["links"]["self"], stream=True, timeout=300) as r:
                r.raise_for_status()
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 22): fh.write(chunk)   # decodes transport gzip
            got = md5(tmp)
            if got != want: raise IOError(f"md5 mismatch {got} != {want}")
            os.replace(tmp, dest); return key, "ok", f["size"]
        except Exception as e:
            err = repr(e)[:200]; time.sleep(10 * (attempt + 1))
    return key, "FAILED " + err, 0
t0 = time.time(); done = 0; total = sum(f["size"] for f in files)
print(f"{len(files)} files, {total/1e9:.2f} GB, {NT} threads", flush=True)
with ThreadPoolExecutor(NT) as ex:
    futs = [ex.submit(get, f) for f in sorted(files, key=lambda f: -f["size"])]
    for fu in as_completed(futs):
        k, s, n = fu.result(); done += n
        print(f"[{time.time()-t0:7.0f}s] {s:8s} {k}  ({done/1e9:.1f}/{total/1e9:.1f} GB)", flush=True)
bad = [fu.result()[0] for fu in futs if fu.result()[1].startswith("FAILED")]
print("FAILED:", bad if bad else "none", flush=True)
