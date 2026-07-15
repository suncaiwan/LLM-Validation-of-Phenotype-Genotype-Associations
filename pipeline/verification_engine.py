"""GWAS + OMIM verification engine (Strong / Moderate / Weak evidence tiers)."""

from __future__ import annotations

import json
import os
import random
import re
import time

import pandas as pd
import requests

VERBOSE = False


def _vprint(*args, **kwargs) -> None:
    if VERBOSE:
        print(*args, **kwargs)


# Set by pipeline.runner.load_and_configure_engine before exec
OMIM_API_KEY_1 = ""
OMIM_API_KEY_2 = ""
OMIM_API_KEY_3 = ""
OMIM_KEY_INDEX: dict[str, int] = {"gene": 0, "snp": 0}


def omim_key_candidates(pipeline_mode: str) -> list[str]:
    if pipeline_mode == "snp":
        ordered = [OMIM_API_KEY_1]
    else:
        ordered = [OMIM_API_KEY_2, OMIM_API_KEY_3]
    return [k.strip() for k in ordered if isinstance(k, str) and k.strip()]


def resolve_omim_key(pipeline_mode: str, advance: bool = False) -> str:
    keys = omim_key_candidates(pipeline_mode)
    if not keys:
        return ""
    idx = OMIM_KEY_INDEX.get(pipeline_mode, 0)
    if advance and len(keys) > 1:
        idx = (idx + 1) % len(keys)
        OMIM_KEY_INDEX[pipeline_mode] = idx
    else:
        OMIM_KEY_INDEX[pipeline_mode] = idx % len(keys)
    return keys[OMIM_KEY_INDEX[pipeline_mode]]


OMIM_API_KEY_GENE = ""  # optional separate key for gene sheet
OMIM_API_KEY_SNP = ""  # optional separate key for SNP sheet
OMIM_API_KEY = ""

# ---------------------------------------------------------------------------
# Which table(s) to run: edit RUN_VERIFICATION_MODES below, then re-run this
# cell (Shift+Enter).
#   None              -> run both gene + snp (default)
#   ["gene"]          -> gene only: phenotype_gene_summary... -> phenotype_gene_verified...
#   ["snp"]           -> snp only: phenotype_snp_summary...  -> phenotype_snp_verified...
#   ["gene", "snp"]   -> same as None
# ---------------------------------------------------------------------------
RUN_VERIFICATION_MODES = None  # e.g. ["gene"] for gene only, ["snp"] for snp only

# OMIM pacing: adaptive gap grows after 429/503, relaxes slowly after successes.
# If you still see 429 immediately, your API key may be over daily quota — set OMIM_ENABLED=False
# to finish the pipeline (GWAS / Ensembl unchanged); try OMIM again later.
OMIM_ENABLED = True
OMIM_ENABLED_GENE = True
OMIM_ENABLED_SNP = True

OMIM_ROW_DELAY_SEC = 3.0
OMIM_MIN_INTERVAL_SEC = 2.0
OMIM_ADAPTIVE_GAP_MAX_SEC = 20.0
OMIM_429_BACKOFF_FLOOR_SEC = 8.0
OMIM_429_COOLDOWN_SEC = 45.0
OMIM_429_BURST_COOLDOWN_AFTER = 2
# After this many long cooldowns in one kernel session, stop all OMIM HTTP for remaining rows
# (pipeline still finishes; GWAS/Ensembl unchanged). Set 0 to disable the circuit breaker.
OMIM_CIRCUIT_BREAKER_AFTER_EVENTS = 2

OMIM_URL = "https://api.omim.org/api/entry/search"
# Per pipeline mode ("gene" | "snp"): cache, throttle, circuit breaker are isolated.
_OMIM_BUCKETS = {}

import random
import time




def _omim_enabled_for(pipeline_mode: str) -> bool:
    if not OMIM_ENABLED:
        return False
    if pipeline_mode == "gene":
        return bool(OMIM_ENABLED_GENE)
    return bool(OMIM_ENABLED_SNP)


def _omim_bucket(pipeline_mode: str) -> dict:
    if pipeline_mode not in _OMIM_BUCKETS:
        _OMIM_BUCKETS[pipeline_mode] = {
            "entry_cache": {},
            "last_request_monotonic": None,
            "adaptive_gap_sec": float(OMIM_MIN_INTERVAL_SEC),
            "disabled_logged": False,
            "burst_cooldown_events": 0,
            "circuit_open": False,
            "circuit_skip_logged": False,
        }
    return _OMIM_BUCKETS[pipeline_mode]


def _omim_global_throttle(b: dict) -> None:
    """Sleep so the next OMIM request starts after adaptive_gap_sec from previous response."""
    gap = float(b["adaptive_gap_sec"])
    if gap <= 0:
        return
    last = b["last_request_monotonic"]
    if last is None:
        return
    now = time.monotonic()
    wait = gap - (now - last)
    if wait > 0:
        time.sleep(wait)


def _omim_bump_gap_on_429(b: dict) -> None:
    floor = float(OMIM_MIN_INTERVAL_SEC)
    cap = float(OMIM_ADAPTIVE_GAP_MAX_SEC)
    b["adaptive_gap_sec"] = min(cap, max(floor, b["adaptive_gap_sec"] * 1.35))
    _vprint("OMIM: adaptive min gap (response -> next request) ->", round(b["adaptive_gap_sec"], 1), "s")


def _omim_relax_gap_on_success(b: dict) -> None:
    floor = float(OMIM_MIN_INTERVAL_SEC)
    b["adaptive_gap_sec"] = max(floor, b["adaptive_gap_sec"] * 0.92)


def _omim_tier_rank(tier: str) -> int:
    return {"Strong": 3, "Weak": 2, "None": 1}.get(tier, 1)


def _omim_max_tier(a: str, b: str) -> str:
    return a if _omim_tier_rank(a) >= _omim_tier_rank(b) else b


def _token_jaccard(pa: str, pb: str) -> float:
    a, b = set(pa.split()), set(pb.split())
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def _classify_omim_phenotype_pair(target_norm: str, omim_norm: str, snp: bool = False) -> str:
    """Match target phenotype to OMIM text. SNP rows: slightly more recall (same High bar)."""
    if not target_norm or not omim_norm:
        return "None"
    if target_norm == omim_norm:
        return "Strong"
    if target_norm in omim_norm or omim_norm in target_norm:
        return "Strong"

    j = _token_jaccard(target_norm, omim_norm)
    low_thresh = 0.42 if snp else 0.5
    if j >= low_thresh:
        return "Weak"

    min_len = 2 if snp else 3
    salient = {x for x in target_norm.split() if len(x) > min_len}
    omim_words = set(omim_norm.split())
    if salient & omim_words:
        return "Weak"

    return "None"


def _omim_collect_strings(obj, max_depth=12, max_strings=48, _count=None):
    """Flatten OMIM nested dict/list to short text snippets (clinicalSynopsis, etc.)."""
    if _count is None:
        _count = [0]
    out = []
    if _count[0] >= max_strings or max_depth <= 0:
        return out
    if isinstance(obj, str):
        t = obj.strip()
        if len(t) > 2:
            out.append(t[:2500])
            _count[0] += 1
    elif isinstance(obj, dict):
        for v in obj.values():
            out.extend(_omim_collect_strings(v, max_depth - 1, max_strings, _count))
    elif isinstance(obj, list):
        for v in obj:
            out.extend(_omim_collect_strings(v, max_depth - 1, max_strings, _count))
    return out


def _entry_gene_symbols(entry: dict) -> set:
    """HGNC-like symbols present on the entry (lowercase, no spaces).

    OMIM's geneMap.geneSymbols is a single comma-separated string (e.g.
    "AKT1, CWS6"), not a JSON list. Split on comma so each alias becomes
    its own set member — otherwise a query for "akt1" never matches the
    unsplit "akt1,cws6" blob and the correct entry gets silently dropped.
    """
    syms = set()

    def add(x):
        if isinstance(x, str) and x.strip():
            for part in x.split(","):
                part = part.strip().lower().replace(" ", "")
                if part:
                    syms.add(part)

    gm = entry.get("geneMap")
    if isinstance(gm, dict):
        for k in ("geneSymbol", "geneSymbols"):
            v = gm.get(k)
            if isinstance(v, str):
                add(v)
            elif isinstance(v, list):
                for x in v:
                    add(x)
        for p in gm.get("phenotypeMapList") or []:
            pm = p.get("phenotypeMap") or {}
            for k in ("geneSymbol", "geneSymbols"):
                v = pm.get(k)
                if isinstance(v, str):
                    add(v)
                elif isinstance(v, list):
                    for x in v:
                        add(x)
    return syms


def _best_omim_for_entry(entry_wrap: dict, target_norm: str, snp_row: bool = False):
    """
    Score one OMIM entry: structured phenotypeMap → clinicalSynopsis → title.
    SNP rows: title-only "High" is downgraded to "Low" (titles are noisy for SNP validation).
    """
    entry = entry_wrap.get("entry", entry_wrap)
    best = "None"
    matched = 0
    basis = "none"

    def absorb(text: str, src: str):
        nonlocal best, matched, basis
        if not text:
            return
        omim_norm = normalize_pheno(text)
        tier = _classify_omim_phenotype_pair(target_norm, omim_norm, snp=snp_row)
        if tier != "None":
            matched += 1
        prev = best
        best = _omim_max_tier(best, tier)
        if best != prev:
            basis = src

    gene_map = entry.get("geneMap") or {}
    phenotype_list = gene_map.get("phenotypeMapList") or []
    for p in phenotype_list:
        pm = p.get("phenotypeMap", {})
        absorb(pm.get("phenotype", "") or "", "phenotype_map")
        inh = pm.get("phenotypeInheritance")
        if isinstance(inh, str):
            absorb(inh, "phenotype_map")

    cs = entry.get("clinicalSynopsis")
    if cs:
        for chunk in _omim_collect_strings(cs):
            absorb(chunk, "clinical_synopsis")

    if best == "None":
        titles = entry.get("titles") or {}
        pref = titles.get("preferredTitle") or titles.get("title") or ""
        absorb(pref, "title")

    if snp_row and best == "Strong" and basis == "title":
        best = "Weak"

    return best, matched, basis


def _omim_retry_wait(attempt: int, response):
    """Seconds to wait before retry (429/503). Honors Retry-After when numeric."""
    jitter = random.uniform(0, 0.5)
    if response is not None:
        ra = response.headers.get("Retry-After")
        if ra:
            try:
                return float(ra) + random.uniform(0, 0.3)
            except ValueError:
                pass
        if response.status_code in (429, 503):
            exp = min(2 ** attempt, 120) + jitter
            return max(float(OMIM_429_BACKOFF_FLOOR_SEC), exp)
    return min(2 ** attempt, 60) + jitter


def _omim_fetch_entry_list(query: str, pipeline_mode: str):
    """OMIM search: structured includes first (PDF), then fallback. Cache & limits are per pipeline_mode."""
    b = _omim_bucket(pipeline_mode)
    tag = f"[{pipeline_mode}]"

    if not _omim_enabled_for(pipeline_mode):
        if not b["disabled_logged"]:
            _vprint(tag, "OMIM disabled for this mode — skipping OMIM HTTP; GWAS / Ensembl unchanged.")
            b["disabled_logged"] = True
        return []
    if b["circuit_open"]:
        if not b["circuit_skip_logged"]:
            _vprint(
                tag,
                "OMIM: circuit open (rate limit) — skipping OMIM for remaining rows in this run. "
                "Re-run this cell to reset; change key or wait for daily quota; or set OMIM_ENABLED_*=False.",
            )
            b["circuit_skip_logged"] = True
        return []

    q = (query or "").strip()
    if not q:
        return []
    cache = b["entry_cache"]
    if q in cache:
        return cache[q]

    for include in ("geneMap,clinicalSynopsis", "geneMap"):
        consecutive_429 = 0
        for attempt in range(8):
            api_key = resolve_omim_key(pipeline_mode)
            if not api_key:
                return []
            params = {
                "search": q,
                "format": "json",
                "limit": 5,
                "include": include,
                "apiKey": api_key,
            }
            try:
                _omim_global_throttle(b)
                r = requests.get(OMIM_URL, params=params, timeout=45)
                b["last_request_monotonic"] = time.monotonic()
                if r.status_code in (429, 503):
                    consecutive_429 += 1
                    _omim_bump_gap_on_429(b)
                    w = _omim_retry_wait(attempt, r)
                    _vprint(tag, "OMIM HTTP", r.status_code, ", retry in", round(w, 1), "s")
                    time.sleep(w)
                    if consecutive_429 >= OMIM_429_BURST_COOLDOWN_AFTER:
                        cooldown = OMIM_429_COOLDOWN_SEC + random.uniform(0, 10)
                        _vprint(
                            tag,
                            "OMIM: sustained 429/503 — cooling down",
                            round(cooldown, 1),
                            "s then retrying same query.",
                            "If this repeats from the first rows, quota may be exhausted: disable OMIM for this mode or try again tomorrow.",
                        )
                        time.sleep(cooldown)
                        consecutive_429 = 0
                        old_key = api_key
                        new_key = resolve_omim_key(pipeline_mode, advance=True)
                        if new_key and new_key != old_key and VERBOSE:
                            _vprint(tag, "OMIM: switching API key after rate limit")
                        if OMIM_CIRCUIT_BREAKER_AFTER_EVENTS > 0:
                            b["burst_cooldown_events"] += 1
                            if b["burst_cooldown_events"] >= OMIM_CIRCUIT_BREAKER_AFTER_EVENTS:
                                b["circuit_open"] = True
                                _vprint(
                                    tag,
                                    "OMIM: circuit breaker — no more OMIM requests for",
                                    pipeline_mode,
                                    "this run after",
                                    b["burst_cooldown_events"],
                                    "long cooldown(s).",
                                )
                                return []
                    continue
                consecutive_429 = 0
                if r.status_code == 400:
                    _vprint(tag, "OMIM HTTP 400 with include=", include, "— trying fallback")
                    break
                if r.status_code != 200:
                    _vprint(tag, "OMIM HTTP:", r.status_code)
                    cache[q] = []
                    return []
                data = r.json()
                out = data.get("omim", {}).get("searchResponse", {}).get("entryList", [])
                cache[q] = out
                _omim_relax_gap_on_success(b)
                return out
            except Exception as ex:
                b["last_request_monotonic"] = time.monotonic()
                _vprint(tag, "OMIM exception:", ex)
                time.sleep(min(2 ** attempt, 6) + random.uniform(0, 0.2))
        continue
    _vprint(tag, "OMIM: giving up after retries for query:", q[:80])
    cache[q] = []
    return []


def _split_mapped_genes(value: str):
    """Split mapped_gene text into candidate symbols."""
    if value is None:
        return []
    s = str(value).strip().lower()
    if s in ("", "nan", "none"):
        return []

    parts = re.split(r"[,;/]", s)
    genes = []
    for g in parts:
        g = g.strip().replace(" ", "")
        if g and g not in genes:
            genes.append(g)
    return genes


def _gene_from_gene_rs_cell(raw) -> str:
    """If cell looks like 'GENE:rs123', return gene symbol for OMIM anchor."""
    if raw is None or (isinstance(raw, float) and pd.isna(raw)):
        return ""
    s = str(raw).strip()
    if ":" not in s:
        return ""
    left = s.split(":", 1)[0].strip()
    if not left or left.lower().startswith("rs"):
        return ""
    if re.fullmatch(r"[A-Za-z][A-Za-z0-9\-]*", left):
        return left.lower().replace(" ", "")
    return ""


def gene_candidates_for_snp_row(row, gwas_df, max_genes=8):
    """SNP rows: genes from GWAS (mapped + reported) + optional Gene column + GENE:rs parse."""
    out = []

    for col in ("Gene", "gene"):
        if col in row.index and row.get(col) is not None and str(row.get(col)).strip().lower() not in ("", "nan", "none"):
            g = str(row.get(col)).strip().lower().replace(" ", "")
            if g and g not in out:
                out.append(g)

    g_hint = _gene_from_gene_rs_cell(row.get("SNP"))
    if g_hint and g_hint not in out:
        out.append(g_hint)

    token = normalize_snp_token(row.get("SNP"))
    if not token or "snps" not in gwas_df.columns:
        return out[:max_genes]

    pat_strict = rf"\b{re.escape(token)}\b"
    mask = gwas_df["snps"].astype(str).str.contains(pat_strict, regex=True, na=False)
    if not mask.any():
        mask = gwas_df["snps"].astype(str).str.contains(re.escape(token), regex=False, na=False)
    subset = gwas_df[mask]

    for _, h in subset.iterrows():
        for key in ("mapped_gene", "reported gene(s)"):
            if key not in h.index:
                continue
            for g in _split_mapped_genes(h.get(key, "")):
                if g and g not in out:
                    out.append(g)
                if len(out) >= max_genes:
                    return out
    return out[:max_genes]


def _omim_pheno_fragment(target_norm: str) -> str:
    """Short phrase for OMIM search: gene + phenotype narrows hits (SNP path only)."""
    stop = {
        "and", "the", "with", "for", "type", "to", "of", "in", "or", "a", "an", "as", "by",
        "on", "at", "is", "are", "be", "has", "have",
    }
    words = [w for w in target_norm.split() if len(w) > 2 and w not in stop][:4]
    return " ".join(words)


def _query_looks_like_rs(q: str) -> bool:
    s = (q or "").strip().lower()
    return s.startswith("rs") and len(s) > 2 and s[2:].replace("_", "").isalnum()


# Genome Browser existence check (Ensembl REST) for SNP rows.
ENSEMBL_REST_BASE = "https://rest.ensembl.org"
_SNP_EXISTS_CACHE = {}


def genome_browser_snp_exists(rsid: str):
    """Return (exists_bool, source, note). Uses Ensembl variation endpoint."""
    token = normalize_snp_token(rsid)
    if not token:
        return False, "Ensembl", "invalid_or_empty_snp"
    if token in _SNP_EXISTS_CACHE:
        return _SNP_EXISTS_CACHE[token]

    url = f"{ENSEMBL_REST_BASE}/variation/human/{token}"
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    try:
        r = requests.get(url, headers=headers, timeout=20)
        if r.status_code == 200:
            out = (True, "Ensembl", "found")
        elif r.status_code == 404:
            out = (False, "Ensembl", "not_found")
        else:
            out = (False, "Ensembl", f"http_{r.status_code}")
    except Exception:
        out = (False, "Ensembl", "request_failed")

    _SNP_EXISTS_CACHE[token] = out
    return out



GENE_EXISTS_CACHE = {}


def genome_browser_gene_exists(raw_symbol: str):
    """True if Ensembl knows this gene symbol."""
    import urllib.parse

    if raw_symbol is None or (isinstance(raw_symbol, float) and pd.isna(raw_symbol)):
        return False, "Ensembl", "missing_gene"
    s = str(raw_symbol).strip()
    if not s or s.lower() in ("nan", "none"):
        return False, "Ensembl", "missing_gene"
    primary = re.split(r"[,;/|]", s, maxsplit=1)[0].strip().replace(" ", "")
    if not primary:
        return False, "Ensembl", "missing_gene"
    key = primary.lower()
    if key in GENE_EXISTS_CACHE:
        return GENE_EXISTS_CACHE[key]
    sym = urllib.parse.quote(primary, safe="")
    url = f"{ENSEMBL_REST_BASE}/lookup/symbol/homo_sapiens/{sym}?content-type=application/json"
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    try:
        r = requests.get(url, headers=headers, timeout=20)
        if r.status_code == 200:
            out = (True, "Ensembl", "gene_found")
        elif r.status_code == 404:
            out = (False, "Ensembl", "gene_not_found")
        else:
            out = (False, "Ensembl", f"http_{r.status_code}")
    except Exception:
        out = (False, "Ensembl", "request_failed")
    GENE_EXISTS_CACHE[key] = out
    time.sleep(float(os.environ.get("ENSEMBL_LOOKUP_SLEEP_SEC", "0.03")))
    return out


def omim_fairness_note(mode: str, anchor: str) -> str:
    """PDF point (5): SNP vs gene tasks differ in OMIM coverage — document per row."""
    if mode == "snp" and anchor == "rs_only":
        return "OMIM is gene–phenotype centric; rs-ID search is unreliable—weight GWAS more."
    if mode == "snp" and anchor == "gene":
        return "SNP row: OMIM via GWAS mapped_gene (recommended vs rs-only)."
    return "Gene-mode: symbol search + structured OMIM phenotypes."


def verify_omim(row, mode, gwas_df):
    """
    OMIM Match = Strong / Weak / None.
    Returns (omim_tier, hit_count, OMIM_anchor, OMIM_Match_Basis, snp_exists, gb_source, gb_note).
    OMIM_anchor in {gene, rs_only, invalid_snp, none}; basis = phenotype_map | clinical_synopsis | title | none.
    """
    # Only input Phenotype is ontology-mapped (EFO->MONDO); OMIM/GWAS side text stays basic-normalized.
    target_norm = normalize_input_phenotype(row.get("Phenotype", ""))
    if target_norm == "":
        return "None", 0, "none", "none", "NA", "NA", "NA"

    if _omim_enabled_for(mode) and not resolve_omim_key(mode):
        _vprint(
            "OMIM api key missing for mode",
            repr(mode),
            "— set omim_api_key_snp / omim_api_key_gene in config.yaml.",
        )
        return "None", 0, "none", "none", "NA", "NA", "omim_api_key_missing"

    queries = []
    anchor = "gene"
    # Ensembl variation lookup is rsID-based; only SNP-mode rows call it. Gene-mode
    # leaves these as n/a so the sheet does not look like a failed SNP check.
    snp_exists = "n/a"
    gb_source = "n/a"
    gb_note = "n/a"

    if mode == "gene":
        gene = str(row.get("Gene", "")).strip()
        if not gene or gene.lower() in ("nan", "none"):
            return "None", 0, "none", "none", "n/a", "n/a", "missing_gene"
        gb_note = "gene_mode: Ensembl rsID check not used (see SNP output sheet)"
        queries = [gene]
        anchor = "gene"
    else:
        snp = normalize_snp_token(row.get("SNP"))
        if not snp:
            return "None", 0, "none", "none", "False", "Ensembl", "invalid_or_empty_snp"

        exists_bool, gb_source, gb_note = _SNP_EXISTS_CACHE[snp]
        snp_exists = "True" if exists_bool else "False"
        if not exists_bool:
            # SNP not found in genome browser -> treat as invalid for OMIM SNP workflow.
            return "None", 0, "invalid_snp", "none", snp_exists, gb_source, gb_note

        genes = gene_candidates_for_snp_row(row, gwas_df, max_genes=8)
        if genes:
            anchor = "gene"
            frag = _omim_pheno_fragment(target_norm)
            queries = []
            if frag:
                queries.append(f"{genes[0]} {frag}")
            for g in genes[:4]:
                queries.append(g)
            seen = set()
            queries = [q for q in queries if q not in seen and not seen.add(q)][:7]
        else:
            queries = [snp]
            anchor = "rs_only"

    best = "None"
    total_hits = 0
    basis_agg = "none"

    for q in queries:
        qnorm = q.strip().lower().replace(" ", "")
        for ew in _omim_fetch_entry_list(q, mode):
            ent = ew.get("entry", ew)
            if not _query_looks_like_rs(q):
                syms = _entry_gene_symbols(ent)
                if syms and qnorm not in syms:
                    continue
            tier, hits, basis = _best_omim_for_entry(ew, target_norm, snp_row=(mode == "snp"))
            total_hits += hits
            prev = best
            best = _omim_max_tier(best, tier)
            if best != prev:
                basis_agg = basis

    return best, total_hits, anchor, basis_agg, snp_exists, gb_source, gb_note


def combine_evidence(omim_tier: str, gwas_tier: str) -> str:
    """Step 4 final evidence level."""
    if omim_tier == "Strong" and gwas_tier == "Strong":
        return "Strong"
    if omim_tier == "Strong" or gwas_tier == "Strong":
        return "Moderate"
    if omim_tier == "Weak" or gwas_tier == "Weak":
        return "Weak"
    return "None"


TABLES = []  # set by runner


def run_verification_pipeline(modes=None, export_audit=True):
    """
    modes: None -> process gene + snp tables.
           Iterable of 'gene' / 'snp' -> only those (e.g. ['gene'] today, ['snp'] tomorrow).
    export_audit: write phenotype_replacement_audit.xlsx when True (once at end).
    """
    if modes is None:
        todo = list(TABLES)
    else:
        want = {m for m in modes}
        todo = [t for t in TABLES if t[2] in want]
        unknown = want - {t[2] for t in TABLES}
        if unknown:
            _vprint("Ignoring unknown modes:", sorted(unknown))
    if not todo:
        raise RuntimeError(
            "Verification TABLES is empty — pipeline misconfigured. "
            "Re-run the Verification cell after restarting the kernel."
        )

    _vprint("Pipeline modes this run:", [t[2] for t in todo])

    for input_xlsx, output_xlsx, mode in todo:
        if not os.path.exists(input_xlsx):
            raise FileNotFoundError(
                f"Verification input not found for mode={mode!r}: {input_xlsx}\n"
                "Run the CSV export cell first (Section 2 → Load CSV and export workbooks)."
            )

        print(f"\n=== Verifying {mode} ===")
        print(f"    input:  {input_xlsx}")
        print(f"    output: {output_xlsx}")
        _vprint("\n==============================")
        _vprint("Verifying:", input_xlsx)

        df = pd.read_excel(input_xlsx)
        print(f"    rows:   {len(df)}")
        _mode_start_t = time.monotonic()

        if mode == "snp" and "SNP" in df.columns:
            def rs_only(x):
                if pd.isna(x):
                    return x
                s = str(x).strip()
                m = re.search("(rs[0-9]+)", s, flags=re.I)
                return m.group(1) if m else s

            df["SNP"] = df["SNP"].map(rs_only)

        gwas_levels = []
        gwas_info = []
        omim_levels = []
        omim_hits = []
        omim_anchors = []
        omim_bases = []
        omim_fairness = []
        snp_exists_flags = []
        gb_sources = []
        gb_notes = []
        final_levels = []

        entity_exists_flags = []
        entity_gb_sources = []
        entity_gb_notes = []
        triple_categories = []

        for i, row in df.iterrows():
            if mode == "gene":
                exists_bool, gb_src0, gb_note0 = genome_browser_gene_exists(row.get("Gene"))
            else:
                snp_tok = normalize_snp_token(row.get("SNP"))
                exists_bool, gb_src0, gb_note0 = genome_browser_snp_exists(snp_tok)

            entity_exists_flags.append("True" if exists_bool else "False")
            entity_gb_sources.append(gb_src0)
            entity_gb_notes.append(gb_note0)

            if not exists_bool:
                gwas_level, gwas_hits = "None", []
                omim_level, hit_count, omim_anchor, omim_basis = "None", 0, "none", "none"
                snp_exists, gb_source, gb_note = "False", gb_src0, gb_note0
                final_level = "Not_Found"
                triple_cat = "Not_Found"
            else:
                gwas_level, gwas_hits = verify_gwas(row, gwas, mode)
                (
                    omim_level,
                    hit_count,
                    omim_anchor,
                    omim_basis,
                    snp_exists,
                    gb_source,
                    gb_note,
                ) = verify_omim(row, mode, gwas)
                final_level = combine_evidence(omim_level, gwas_level)
                if final_level == "None":
                    triple_cat = "Unmatched"
                elif final_level == "Not_Found":
                    triple_cat = "Not_Found"
                else:
                    triple_cat = "Matched"

            triple_categories.append(triple_cat)

            gwas_levels.append(gwas_level)
            gwas_info.append(json.dumps(gwas_hits) if gwas_hits else "")
            omim_levels.append(omim_level)
            omim_hits.append(hit_count)
            omim_anchors.append(omim_anchor)
            omim_bases.append(omim_basis)
            omim_fairness.append(omim_fairness_note(mode, omim_anchor))
            snp_exists_flags.append(snp_exists)
            gb_sources.append(gb_source)
            gb_notes.append(gb_note)
            final_levels.append(final_level)

            # Unconditional progress heartbeat (independent of VERBOSE) so a
            # multi-hour run doesn't look "stuck" with no output. Printed
            # every 5 rows, plus always on the very first and last row.
            done = i + 1
            if done % 5 == 0 or done == 1 or done == len(df):
                elapsed = time.monotonic() - _mode_start_t
                rate = done / elapsed if elapsed > 0 else 0.0
                remaining_sec = (len(df) - done) / rate if rate > 0 else float("inf")
                pct = 100.0 * done / len(df)
                print(
                    f"    [{mode}] {done}/{len(df)} ({pct:.1f}%) "
                    f"elapsed={elapsed / 60:.1f}min "
                    f"remaining≈{remaining_sec / 60:.1f}min",
                    flush=True,
                )

            if resolve_omim_key(mode) and exists_bool:
                time.sleep(OMIM_ROW_DELAY_SEC)

        df["GWAS_Support"] = gwas_levels
        df["OMIM_Match"] = omim_levels
        df["OMIM_anchor"] = omim_anchors
        df["OMIM_Match_Basis"] = omim_bases
        df["OMIM_fairness_note"] = omim_fairness
        df["SNP_Exists_GenomeBrowser"] = snp_exists_flags
        df["GenomeBrowser_Source"] = gb_sources
        df["GenomeBrowser_Note"] = gb_notes
        df["Evidence_Level"] = final_levels
        df["Triple_Category"] = triple_categories
        df["Ensembl_Entity_Exists"] = entity_exists_flags
        if mode == "gene":
            df["GENE_Exists_GenomeBrowser"] = entity_exists_flags
            if "SNP_Exists_GenomeBrowser" in df.columns:
                del df["SNP_Exists_GenomeBrowser"]
        else:
            df["SNP_Exists_GenomeBrowser"] = entity_exists_flags
            if "GENE_Exists_GenomeBrowser" in df.columns:
                del df["GENE_Exists_GenomeBrowser"]
        df["GenomeBrowser_Source"] = entity_gb_sources
        df["GenomeBrowser_Note"] = entity_gb_notes
        df["omim_hit_count"] = omim_hits
        df["gwas_additional_information"] = gwas_info

        df.to_excel(output_xlsx, index=False)
        print(f"Saved: {output_xlsx} ({len(df)} rows)")
        _vprint("Saved:", output_xlsx)

    if export_audit:
        export_phenotype_replacement_audit("phenotype_replacement_audit.xlsx")


