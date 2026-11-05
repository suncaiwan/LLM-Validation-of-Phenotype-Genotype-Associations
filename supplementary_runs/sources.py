"""Extract web search sources from stored model responses and classify each URL by domain.

    python sources.py --glob "runs/*/*.json" --out sources.csv
"""
import argparse
import glob
import json
import re
import time
from pathlib import Path
from urllib.parse import urlparse

import pandas as pd
import requests

HERE = Path(__file__).parent

# ----------------------------------------------------------------------------- domain classification
CURATED = ("omim.org", "orpha.net", "orphanet", "clinicalgenome.org", "thegencc.org", "malacards.org", "genecards.org", "uniprot.org", "opentargets.org",
           "ensembl.org", "monarchinitiative.org", "disgenet", "genome.ucsc.edu", "gtexportal.org", "kegg.jp", "genome.jp", "pharmgkb.org", "string-db.org",
           "reactome.org", "hpo.jax.org", "clinvar", "dbsnp", "genenames.org", "alliancegenome.org", "gwascatalog.org", "decipher", "gnomad", "mondo", "ebi.ac.uk/gwas",
           "ebi.ac.uk/ols", "ebi.ac.uk/efo", "proteinatlas.org", "ncbi.nlm.nih.gov/gene", "ncbi.nlm.nih.gov/snp", "ncbi.nlm.nih.gov/clinvar", "ncbi.nlm.nih.gov/medgen",
           "ncbi.nlm.nih.gov/variation", "ncbi.nlm.nih.gov/projects/snp", "ncbi.nlm.nih.gov/omim")
LITERATURE = ("pubmed.ncbi.nlm.nih.gov", "pmc.ncbi.nlm.nih.gov", "ncbi.nlm.nih.gov/pmc", "ncbi.nlm.nih.gov/pubmed", "europepmc.org", "nature.com", "sciencedirect.com",
              "link.springer.com", "springer.com", "academic.oup.com", "onlinelibrary.wiley.com", "wiley.com", "cell.com", "frontiersin.org", "plos.org", "biomedcentral.com",
              "mdpi.com", "bmj.com", "thelancet.com", "jamanetwork.com", "nejm.org", "pnas.org", "science.org", "biorxiv.org", "medrxiv.org", "ahajournals.org",
              "tandfonline.com", "sagepub.com", "karger.com", "jci.org", "dovepress.com", "elifesciences.org", "genome.cshlp.org", "genetics.org", "ajhg.org",
              "hindawi.com", "oncotarget.com", "aging-us.com", "researchgate.net", "semanticscholar.org", "doi.org", "jbc.org", "nih.gov/pmc")
REFERENCE = ("ncbi.nlm.nih.gov/books", "genereviews", "medlineplus.gov", "rarediseases.info.nih.gov", "cancer.gov", "cdc.gov", "who.int", "nhs.uk",
             "merckmanuals.com", "mayoclinic.org", "clevelandclinic.org", "hopkinsmedicine.org", "annualreviews.org", "nih.gov", "ghr.nlm.nih.gov", "rarediseases.org",
             "arthritis.org", "heart.org", "diabetes.org", "msdmanuals.com", "statpearls", "cochranelibrary.com")
GENERAL = ("wikipedia.org", "wikidata.org", "reddit.com", "quora.com", "youtube.com", "healthline.com", "webmd.com", "medicalnewstoday.com", "23andme.com",
           "examine.com", "facebook.com", "medium.com", "hmpgloballearningnetwork.com", "verywellhealth.com", "everydayhealth.com", "drugs.com", "wikimedia.org")


def category(url):
    u = url.lower()
    d = urlparse(u).netloc.replace("www.", "")
    key = d + urlparse(u).path
    # specific NCBI paths are checked first
    for tag, lst in (("curated_database", CURATED), ("review_or_reference", ("ncbi.nlm.nih.gov/books", "genereviews", "statpearls")), ("primary_literature", LITERATURE),
                     ("review_or_reference", REFERENCE), ("general_web", GENERAL)):
        if any(k in key for k in lst):
            return tag
    return "other"


# ----------------------------------------------------------------------------- extraction per provider
def _src(**kw):
    base = {"query": None, "rank": None, "url": None, "title": None, "page_age": None, "cited_in_output": False, "source_note": ""}
    base.update(kw)
    return base


def extract(rec):
    prov, raw = rec["provider"], rec.get("raw") or {}
    out = []
    if prov == "anthropic":
        queries, cited = {}, set()
        for b in raw.get("content", []):
            if b["type"] == "server_tool_use":
                queries[b["id"]] = (b.get("input") or {}).get("query")
            for c in b.get("citations") or []:
                if c.get("url"):
                    cited.add(c["url"])
        g = 0
        for b in raw.get("content", []):
            if b["type"] == "web_search_tool_result":
                cont = b["content"]
                if isinstance(cont, list):
                    for i, r in enumerate(cont, 1):
                        g += 1
                        out.append(_src(query=queries.get(b["tool_use_id"]), rank=i, global_rank=g, url=r.get("url"), title=r.get("title"), page_age=r.get("page_age"),
                                        cited_in_output=r.get("url") in cited))
                else:
                    out.append(_src(query=queries.get(b["tool_use_id"]), source_note=f"search error: {json.dumps(cont)[:120]}"))
        for q in queries.values():
            if not any(s["query"] == q for s in out):
                out.append(_src(query=q, source_note="query with no returned results"))
    elif prov == "openai":
        cited = {a.get("url") for it in raw.get("output", []) if it.get("type") == "message" for blk in it.get("content", []) for a in (blk.get("annotations") or []) if a.get("type") == "url_citation"}
        g = 0
        for it in raw.get("output", []):
            if it.get("type") == "web_search_call":
                act = it.get("action") or {}
                q = act.get("query") or ("; ".join(act.get("queries") or []) or None)
                srcs = act.get("sources") or []
                if not srcs:
                    out.append(_src(query=q, source_note=f"search call, no sources returned (action type {act.get('type')})"))
                for i, s in enumerate(srcs, 1):
                    g += 1
                    out.append(_src(query=q, rank=i, global_rank=g, url=s.get("url"), title=s.get("title"), cited_in_output=s.get("url") in cited))
        for it in raw.get("output", []):
            if it.get("type") == "message":
                for blk in it.get("content", []):
                    for a in blk.get("annotations") or []:
                        if a.get("type") == "url_citation" and not any(s["url"] == a.get("url") for s in out):
                            out.append(_src(url=a.get("url"), title=a.get("title"), cited_in_output=True, source_note="url_citation only (not in action.sources)"))
    elif prov == "gemini":
        cand = (raw.get("candidates") or [{}])[0]
        gm = cand.get("grounding_metadata")
        if gm:
            qs = gm.get("web_search_queries") or []
            chunks = gm.get("grounding_chunks") or []
            used = {i for sp in (gm.get("grounding_supports") or []) for i in (sp.get("grounding_chunk_indices") or [])}
            q = "; ".join(qs) if qs else None
            if not chunks:
                out.append(_src(query=q, source_note="queries only, no sources"))
            for i, ch in enumerate(chunks):
                w = ch.get("web") or {}
                out.append(_src(query=q, rank=i + 1, global_rank=i + 1, url=w.get("uri"), title=w.get("title"), cited_in_output=i in used,
                                source_note="Gemini grounding URI is a redirect; title is the domain" if "vertexaisearch" in (w.get("uri") or "") else ""))
    return out


# ----------------------------------------------------------------------------- relevance
UA = {"User-Agent": "Mozilla/5.0 (compatible; research)"}


def fetch_text(url):
    try:
        r = requests.get(url, headers=UA, timeout=20)
        if r.status_code != 200 or "text/html" not in r.headers.get("content-type", "") and "text" not in r.headers.get("content-type", ""):
            return None, f"HTTP {r.status_code}"
        t = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", r.text[:600000], flags=re.S | re.I)
        t = re.sub(r"<[^>]+>", " ", t)
        return re.sub(r"\s+", " ", t), "fetched"
    except Exception as e:
        return None, type(e).__name__


def sides(rec):
    """Return (entity terms, phenotype terms) for one call."""
    task, inp, items = rec["task"], rec["input"], rec.get("items") or []
    if task.startswith("phenotype"):
        ent = set()
        for i in items:
            for part in str(i).split(":"):
                if len(part) >= 3:
                    ent.add(part.strip())
        return ent, {inp.lower()}
    return {inp}, {str(i).lower() for i in items if len(str(i)) >= 4}


def relevance(text, ent, phen):
    has_e = any(re.search(rf"(?<![A-Za-z0-9]){re.escape(e)}(?![A-Za-z0-9])", text) for e in ent)
    tl = text.lower()
    has_p = any(p in tl for p in phen)
    return "both" if has_e and has_p else "entity_only" if has_e else "phenotype_only" if has_p else "none"


def build(paths, fetch=True):
    rows, cache = [], {}
    for f in sorted(paths):
        rec = json.load(open(f))
        if not rec.get("search") or rec.get("error"):
            continue
        ent, phen = sides(rec)
        srcs = extract(rec)
        for s in srcs:
            row = {"model": rec["model"], "config": rec.get("config"), "input": rec["input"], "task": rec["task"], "call_id": Path(f).stem, **s}
            row["domain"] = urlparse(s["url"]).netloc.replace("www.", "") if s["url"] else None
            row["category"] = category(s["url"]) if s["url"] else None
            if s["url"]:
                text, st = (None, "not fetched")
                if fetch:
                    if s["url"] not in cache:
                        cache[s["url"]] = fetch_text(s["url"]); time.sleep(0.3)
                    text, st = cache[s["url"]]
                if text and len(text) < 1000:
                    text, st = None, f"page text too short ({len(text)} characters)"
                if text:
                    row["relevance"], row["relevance_basis"] = relevance(text, ent, phen), "page content (fetched)"
                else:
                    meta = f"{s['title'] or ''} {s['url']}"
                    row["relevance"], row["relevance_basis"] = relevance(meta, ent, phen), f"title and URL only ({st})"
            else:
                row["relevance"], row["relevance_basis"] = None, None
            rows.append(row)
    cols = ["model", "config", "input", "task", "call_id", "query", "rank", "global_rank", "url", "domain", "title", "page_age", "cited_in_output", "category", "relevance", "relevance_basis", "source_note"]
    return pd.DataFrame(rows).reindex(columns=cols)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--glob", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-fetch", action="store_true")
    a = ap.parse_args()
    paths = [p for g in a.glob for p in glob.glob(str(HERE / g))]
    df = build(paths, fetch=not a.no_fetch)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)
    print(len(df), "source rows from", len(paths), "files ->", a.out)
