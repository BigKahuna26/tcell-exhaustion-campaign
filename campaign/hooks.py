"""Campaign hooks, loaded by harness/cli.py (campaign.toml: hooks = "hooks.py").

on_worker_submit(task, payload, files_dir, task_dir) -> list of problems (empty = accept)
  * stage >= 2: no worker script may read sealed labels or validation-role benchmark files (leakage guard);
  * kind == "method": the frozen files must still match the hashes stamped at init; predictions/ must exist;
    benchmarks/score.py is run on them and score.json is written next to the result; the worker's verdict must
    agree with the frozen adoption rule (SUPPORTED only if adopted). A disagreement is returned as a problem that
    shows the scores, so the worker learns its score only by submitting, never by tuning against it.
  * every stage: the Box 2 gate (box2_problems) -- a cell-population name that is not in
    campaign/state_vocabulary.csv must carry a marker-level definition in analyst_supplied.
gate_plugin(campaign, stage, accepted_tasks) -> list of problems
  * stage 2: every accepted method task carries a score.json produced by the frozen scorer.
"""
import glob, hashlib, json, os, re, subprocess, sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FORBIDDEN = [r"_sealed", r"truth\w*\.csv", r"GSE156728_CD8T_validation", r"GSE286827_TumorSpecific", r"GSE286827_CD8T_all",
             r"GSE266919_CD8T", r"memory_dilution_pools"]


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _leaks(files_dir):
    hits = []
    for p in glob.glob(os.path.join(files_dir, "**", "*"), recursive=True):
        if os.path.isfile(p) and p.endswith((".py", ".R", ".r", ".ipynb", ".sh", ".jl")):
            txt = open(p, errors="ignore").read()
            for pat in FORBIDDEN:
                if re.search(pat, txt):
                    hits.append("%s references %s" % (os.path.relpath(p, files_dir), pat))
    return hits


def _baselines():
    p = os.path.join(REPO, "benchmarks", "baselines.csv")
    import csv
    return list(csv.DictReader(open(p)))


def adoption(score):
    """Frozen Stage-2 hit rule (brief): complete, composite and worst held-out group above every baseline, floors pass."""
    if not score.get("complete"):
        return False, "incomplete: criteria assessed %s" % score.get("criteria_assessed")
    bl = _baselines()
    best_comp = max(float(b["composite"]) for b in bl); best_c2 = max(float(b["C2"]) for b in bl)
    c2 = score["criteria"]["C2"]["value"]; floors = all(score.get("floors", {}).values())
    ok = score["composite"] > best_comp and c2 > best_c2 and floors
    return ok, "composite %.4f vs best baseline %.4f; worst held-out macro-F1 %.4f vs %.4f; floors %s" % (
        score["composite"], best_comp, c2, best_c2, score.get("floors"))


def on_worker_submit(task, payload, files_dir, task_dir):
    # Stage 1 reproduces papers and may read every staged file (s1-06 reproduces Zheng 2021 across all cancers).
    # From Stage 2 on, workers develop methods and findings: validation data is for the scorer and validators only.
    problems = ["leakage: " + h for h in _leaks(files_dir)] if int(task.get("stage", 1)) >= 2 else []
    problems += box2_problems(payload)   # Masopust Box 2: invented state names need a marker definition
    if task.get("kind") != "method" or problems:
        return problems
    cfg = json.load(open(os.path.join(os.path.dirname(os.path.dirname(str(task_dir))), "config.json")))
    for key, rel in (("scorer_sha256", "benchmarks/score.py"), ("canonical_states_sha256", "benchmarks/canonical_states.csv"),
                     ("benchmark_manifest_sha256", "benchmarks/benchmark_manifest.csv"), ("split_sha256", "data/januszyk_split_v1.csv")):
        want = cfg.get("hashes", {}).get(key)
        if want and _sha(os.path.join(REPO, rel)) != want:
            problems.append("frozen file %s changed since init (sha256 mismatch) -- results cannot be scored" % rel)
    pred = os.path.join(files_dir, "predictions")
    if not os.path.isdir(pred):
        return problems + ["method task without files_dir/predictions/ (see benchmarks/README.md)"]
    if problems:
        return problems
    # Predictions are frozen the first time they are scored: a resubmission may correct the verdict or the text,
    # never the predictions (otherwise the revealed scores could be used for tuning). A new method is a follow-up.
    fp = hashlib.sha256()
    for p in sorted(glob.glob(os.path.join(pred, "**", "*"), recursive=True)):
        if os.path.isfile(p) and os.path.basename(p) != "run_record.json":
            fp.update(os.path.relpath(p, pred).encode()); fp.update(_sha(p).encode())
    fp = fp.hexdigest()
    frozen = os.path.join(str(task_dir), "predictions_frozen.sha256")
    if os.path.exists(frozen):
        if open(frozen).read().strip() != fp:
            return ["predictions changed after the frozen scorer had scored them (fingerprint %s != %s); "
                    "a changed method is a new task: propose it as a follow-up" % (fp[:12], open(frozen).read()[:12])]
    out = os.path.join(str(task_dir), "score.json")
    r = subprocess.run([sys.executable, os.path.join(REPO, "benchmarks", "score.py"), "--pred", pred,
                        "--data", os.environ.get("TCELL_DATA", ""), "--out", out], capture_output=True, text=True)
    if r.returncode != 0:
        return ["scorer failed: " + (r.stderr or r.stdout)[-800:]]
    if not os.path.exists(frozen):
        open(frozen, "w").write(fp)  # frozen only once scores exist
    score = json.load(open(out))
    json.dump(score, open(os.path.join(files_dir, "score.json"), "w"), indent=1)
    bad_cov = {k: v for k, v in score["coverage"].items() if v != "ok"}
    adopted, why = adoption(score)
    outcome = (payload.get("verdict") or {}).get("outcome")
    summary = {k: (round(v["value"], 4) if v.get("value") is not None else None) for k, v in score["criteria"].items()}
    if adopted and outcome != "SUPPORTED":
        problems.append("frozen scorer ADOPTS this method (%s) but verdict.outcome is %r; scores %s" % (why, outcome, summary))
    if not adopted and outcome == "SUPPORTED":
        problems.append("frozen scorer does NOT adopt this method (%s) but verdict.outcome is SUPPORTED; scores %s; "
                        "missing predictions: %s" % (why, summary, bad_cov))
    return problems


def gate_plugin(campaign, stage, accepted):
    if stage != 2:
        return []
    want = campaign.config.get("hashes", {}).get("scorer_sha256")
    p = []
    for t in accepted:
        if t["kind"] != "method":
            continue
        s = os.path.join(str(campaign.tdir(t["id"])), "score.json")
        if not os.path.exists(s):
            p.append("%s has no score.json" % t["id"]); continue
        if want and json.load(open(s)).get("scorer_sha256") != want:
            p.append("%s was scored with a different scorer" % t["id"])
    return p


# --- Box 2 gate -------------------------------------------------------------------------------
# Masopust et al. 2026 (Nat Rev Immunol 26:298-313) Box 2: state in the methods the criteria by which
# each named cell population is defined. Their single-cell example defines a progenitor-exhausted
# population as the CD8 cells in a cluster with elevated TCF7, PDCD1 and CXCR5. This gate enforces that
# for every submission: a population name that is not in campaign/state_vocabulary.csv (the ten frozen
# canonical states plus the published Masopust / Chung / Januszyk / benchmark-dataset labels) must be
# defined at marker level in analyst_supplied, or submit refuses the payload. docs/nomenclature.md s6.
#
# Detection is deliberately narrow, because a false positive costs an agent a submit round trip:
#   * the token must look like a T-cell population name AND carry a lowercase letter after the first
#     character (so gene symbols and acronyms -- TOX, TCF7, TNFRSF9, TCGA -- never match; an ALL-CAPS
#     invented name is the known blind spot, and AGENTS.md rule 9 covers it in prose);
#   * it must sit within POP_WINDOW characters of a population word ("cells", "cluster", "state", ...);
#   * a trailing "-like" is stripped before lookup, so "Tpex-like" resolves to the published tpex;
#   * ordinary English words that begin with a capital T are stop-listed.
# Scanned fields: summary, replication_structure, findings[].claim/.evidence, verdict.value/.reason,
# artifacts[].description. Not scanned: commands_run, scripts, followups, analyst_supplied itself.

POP_WINDOW = 80
_POP_CONTEXT = re.compile(r"cell|cluster|state|subset|population|compartment|phenotype|lineage|annotat", re.I)
_NAME_TOKEN = re.compile(r"\b(?:CD[48][._ -]?)?T[A-Za-z][A-Za-z0-9]{0,11}(?:[-_.][A-Za-z0-9+]{1,12}){0,3}\+?")
_GENE_TOKEN = re.compile(r"\b[A-Z][A-Z0-9]{2,9}\b")
_METHODS_ACRONYMS = {"RNA", "DNA", "UMI", "UMAP", "PCA", "TSNE", "AUC", "AUROC", "CSV", "GEO", "GSE", "SCENIC",
                     "ATAC", "HVG", "KNN", "ARI", "NMI", "ASW", "CPM", "TPM", "LOO", "CI", "SD", "SEM", "ECDF"}
_ENGLISH_T = {
    "the", "this", "that", "these", "those", "then", "than", "there", "their", "they", "them", "thus",
    "though", "through", "throughout", "therefore", "thereby", "thereafter", "to", "too", "two", "three",
    "total", "type", "types", "typical", "typically", "test", "tests", "tested", "testing", "table", "tables",
    "taken", "taking", "term", "terms", "terminal", "terminally", "transcript", "transcripts", "transcription",
    "transcriptional", "training", "trained", "train", "transfer", "transferred", "true", "truth", "tumour",
    "tumor", "tumours", "tumors", "tissue", "tissues", "time", "times", "top", "together", "threshold",
    "thresholds", "task", "tasks", "tool", "tools", "track", "tracked", "trend", "trends", "technical",
    "technique", "techniques", "temporal", "tend", "tends", "theory", "thin", "thinned", "thinning",
    "tolerance", "took", "topic", "translate", "translation", "treatment", "treatments", "treated", "trial",
    "trials", "trivial", "try", "trying", "turn", "turned", "twice", "twenty", "toward", "towards", "tuning",
    "tuned", "takes", "take", "tally", "target", "targets", "targeted", "ten", "text",
}


def _norm_name(tok):
    """Fold a population name to a comparison key: lowercase, punctuation-free, no trailing '-like'."""
    t = tok.strip().lower().rstrip("+")
    for suf in ("-like", "_like", " like", "like"):
        if t.endswith(suf) and len(t) > len(suf) + 1:
            t = t[: -len(suf)]
            break
    return re.sub(r"[^a-z0-9]", "", t)


def _vocabulary_rows():
    import csv
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "state_vocabulary.csv")
    return [r["name"] for r in csv.DictReader(open(p)) if r.get("name")]


def published_vocabulary():
    """Normalised keys of every published population name (campaign/state_vocabulary.csv)."""
    return {_norm_name(n) for n in _vocabulary_rows()}


def _mask_published(text):
    """Blank out published names, longest first, so a sub-token of one cannot be flagged.

    Without this, "CD8.c14.Tex.TCF7" (a Zheng meta.cluster) scans as the sub-token "Tex.TCF7".
    Boundaries are alphanumeric-aware, so masking "tex" does not eat the "Tex" of an invented
    "Texglyco". Replacement keeps the original length, so offsets into the text stay valid.
    """
    for name in sorted(_vocabulary_rows(), key=len, reverse=True):
        pat = r"(?<![A-Za-z0-9])" + re.escape(name) + r"(?![A-Za-z0-9])"
        text = re.sub(pat, lambda m: " " * len(m.group(0)), text, flags=re.I)
    return text


def _scanned_text(payload):
    out = [payload.get("summary") or "", payload.get("replication_structure") or ""]
    v = payload.get("verdict") or {}
    out += [v.get("value") or "", v.get("reason") or ""]
    for f in payload.get("findings") or []:
        out += [f.get("claim") or "", f.get("evidence") or ""]
    for a in payload.get("artifacts") or []:
        out.append(a.get("description") or "")
    return [t for t in out if t]


def _defined_names(payload):
    """{normalised name: True} for analyst_supplied entries that give >= 2 marker genes, Box 2 style."""
    defined = {}
    for e in payload.get("analyst_supplied") or []:
        text = " ".join(str(e.get(k) or "") for k in ("what", "why_not_staged", "verifiable_how"))
        markers = {g for g in _GENE_TOKEN.findall(text) if g not in _METHODS_ACRONYMS}
        for tok in _NAME_TOKEN.findall(_mask_published(text)):
            defined.setdefault(_norm_name(tok), False)
            if len(markers) >= 2:
                defined[_norm_name(tok)] = True
    return defined


# All-caps tokens that EXTEND a T cell state prefix (TEXGLYCO, TRMLIKE, TPEXNEW) are candidate
# invented names, not gene symbols. The prefix list is the state roots in Masopust 2026 Table 5
# and docs/nomenclature.md; the trailing {2,} requires real extra characters, so the bare state
# names themselves fall through to the vocabulary check rather than being flagged here.
_STATE_PREFIX_EXTENSION = re.compile(
    r"^(?:TEXTERM|TEXPROG|TEXINT|TEXEFF|TEMRA|TSCM|TPEX|TEX|TRM|TEM|TCM|TREG|TFH|TH1|TH2|TH17)"
    r"[A-Z0-9]{2,}$")


def box2_problems(payload):
    """Masopust Box 2: every invented population name needs a marker-level definition. [] = pass."""
    vocab = published_vocabulary()
    defined = _defined_names(payload)
    undefined, no_markers = {}, {}
    for raw in _scanned_text(payload):
        text = _mask_published(raw)
        for m in _NAME_TOKEN.finditer(text):
            tok = m.group(0)
            body = tok.split("/")[-1]
            if not re.search(r"[a-z]", body[1:]):          # gene symbols / acronyms are all upper case
                # ...but an invented state name can be all upper case too, and skipping every
                # all-caps token let TEXGLYCO through the gate while Tex-glyco was caught. Only
                # tokens that EXTEND a known T cell state prefix are pulled back in; a bare gene
                # symbol (GZMB, PDCD1, TOX) matches no prefix and is still skipped, and a
                # published all-caps name is caught by the vocabulary check just below.
                if not _STATE_PREFIX_EXTENSION.match(body):
                    continue
            key = _norm_name(tok)
            if key in vocab or key in _ENGLISH_T or tok.lower() in _ENGLISH_T:
                continue
            if _norm_name(re.sub(r"^CD[48][._ -]?", "", tok)) in _ENGLISH_T:
                continue
            window = text[max(0, m.start() - POP_WINDOW): m.end() + POP_WINDOW]
            if not _POP_CONTEXT.search(window):
                continue
            if key not in defined:
                undefined[tok] = True
            elif not defined[key]:
                no_markers[tok] = True
    p = []
    for tok in sorted(undefined):
        p.append("Box 2: %r is not in campaign/state_vocabulary.csv and has no definition in "
                 "analyst_supplied. Masopust 2026 Box 2 asks that every named cell population be defined "
                 "in the methods; add an analyst_supplied entry naming %r with at least two markers and "
                 "their direction (e.g. 'TCF7+, PDCD1+, CXCR5+'), or use a published name "
                 "(docs/nomenclature.md)." % (tok, tok))
    for tok in sorted(no_markers):
        p.append("Box 2: %r is described in analyst_supplied but without a marker-level definition. "
                 "Give at least two gene or protein markers with direction; 'a cluster with a high "
                 "exhaustion score' is not a definition (docs/nomenclature.md section 6)." % tok)
    return p
