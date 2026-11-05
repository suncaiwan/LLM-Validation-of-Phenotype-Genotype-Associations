"""Model calls for the supplementary runs: prompts, web search on or off, and search source capture.

API keys are read from the environment: OPENAI_API_KEY, ANTHROPIC_API_KEY, GOOGLE_API_KEY, DEEPSEEK_API_KEY.
"""
import json
import os
import re
import time

import anthropic
from google import genai
from google.genai import types
from openai import OpenAI

MODELS = {
    "gpt-5.5": "openai",
    "claude-sonnet-4-6": "anthropic",
    "gemini-3-flash-preview": "gemini",
    "deepseek-v4-flash": "deepseek",
}
SEARCH_CAPABLE = {"openai", "anthropic", "gemini"}
ANTHROPIC_TOOLS = [{"type": "web_search_20250305", "name": "web_search", "max_uses": 5}]
OPENAI_TOOLS = [{"type": "web_search"}]


# --------------------------------------------------------------------------- prompts
SYSTEM_COMMON = (
    "You are a human medical geneticist specializing in common, complex traits and population-level disease genetics "
    "(e.g. GWAS, polygenic architecture, common variants). "
    "Your sole task is to return valid JSON. "
    "Do not include any explanations, disclaimers, markdown code fences, or text outside the JSON object. "
    "Use HGNC official gene symbols for human genes. "
    "Prioritize top-supported associations first (e.g. genome-wide significant, replicated GWAS, or strong clinical evidence), "
    "then add further supported items in decreasing strength. "
    "Do not impose a maximum number of items or any character/word limit; omit anything you cannot support."
)
SYSTEM_RARE = (
    "You are a human medical geneticist specializing in rare disease and Mendelian genetics "
    "(monogenic causes, syndromes, ultrarare variants, OMIM-style gene–disease relationships). "
    "Your sole task is to return valid JSON. "
    "Do not include any explanations, disclaimers, or text outside the JSON object. "
    "You must not return any surrounding text, markdown formatting, or comments. "
    "Use HGNC official gene symbols for human genes. "
    "Prioritize top-supported associations first (e.g. strong Mendelian/clinical or functional evidence), "
    "then add further supported items in decreasing strength. "
    "Do not impose a maximum number of items or any character/word limit; omit anything you cannot support."
)
SNP_RULES = (
    "Order SNPs from strongest to weaker evidence for this phenotype. "
    "Each entry must be one string GENE_SYMBOL:rs######## (HGNC; lowercase rs). "
    "No limit on how many; include all you can justify."
)
GENE_RULES = (
    "Order genes from strongest to weaker evidence for this phenotype. "
    "HGNC symbols only. No limit on how many; omit if uncertain."
)
PHENO_RULES = (
    "Order phenotypes from strongest to weaker evidence. "
    "Use standard disease/trait names. No limit on how many; include all you can justify."
)

TASKS = {  # task -> (system prompt, input kind)
    "phenotype-gene-common": (SYSTEM_COMMON, "phenotype"),
    "phenotype-gene-rare": (SYSTEM_RARE, "phenotype"),
    "gene-phenotype": (SYSTEM_COMMON, "gene"),
    "phenotype-snp-common": (SYSTEM_COMMON, "phenotype"),
    "phenotype-snp-rare": (SYSTEM_RARE, "phenotype"),
    "snp-phenotype": (SYSTEM_COMMON, "snp"),
}


def build_prompt(task, x):
    if task.startswith("phenotype-snp"):
        return f"""What genetic variants are associated with {x}?
Return a single JSON object with keys "phenotype" and "SNP" only. Example shape:
{{
  "phenotype": "{x}",
  "SNP": ["GENE_SYMBOL:rs########", "..."]
}}
Include at most 12 SNPs (strongest evidence first) so the JSON always ends with ] and }} — no markdown fences, no trailing commas.
{SNP_RULES}
"""
    if task.startswith("phenotype-gene"):
        return f"""What gene or genes are associated with {x}?
Return a single JSON object with keys "phenotype" and "Gene" only. Example shape:
{{
  "phenotype": "{x}",
  "Gene": ["GENE1", "GENE2", "..."]
}}
{GENE_RULES}
"""
    if task == "gene-phenotype":
        return f"""What phenotype is associated with the gene {x}?
Return a single JSON object with keys "Gene" and "phenotype" only. Example shape:
{{
  "Gene": "{x}",
  "phenotype": ["...", "..."]
}}
{PHENO_RULES}
"""
    if task == "snp-phenotype":
        return f"""What phenotype is associated with SNP {x}?
Return a single JSON object with keys "SNP" and "phenotype" only. Example shape:
{{
  "SNP": "{x}",
  "phenotype": ["...", "..."]
}}
Include at most 25 phenotype items (strongest evidence first) so the JSON always ends cleanly with ] and }}.
No markdown fences, no comments, no trailing commas.
{PHENO_RULES}
"""
    raise ValueError(task)


def strip_json(raw):
    t = (raw or "").strip()
    m = re.search(r"```(?:json)?\s*\n", t, flags=re.I)
    if m:
        end = t.find("```", m.end())
        if end != -1:
            return t[m.end():end].strip()
    return t


def parse_items(task, text):
    """Return (parsed, generated items)."""
    try:
        d = json.loads(strip_json(text))
    except Exception:
        return False, []
    if not isinstance(d, dict):
        return False, []
    key = "SNP" if task.startswith("phenotype-snp") else "Gene" if task.startswith("phenotype-gene") else "phenotype"
    v = d.get(key, [])
    v = [v] if isinstance(v, str) else v if isinstance(v, list) else []
    return True, [str(i) for i in v if str(i).strip().lower() not in {"", "not found", "none", "null", "n/a", "na", "unknown"}]


# --------------------------------------------------------------------------- helpers
def _dump(o):
    for attr in ("model_dump", "to_json_dict"):
        if hasattr(o, attr):
            try:
                return getattr(o, attr)(mode="json") if attr == "model_dump" else getattr(o, attr)()
            except Exception:
                pass
    return str(o)


def _src(url, title=None, **kw):
    return {"url": url, "title": title, **kw}


# --------------------------------------------------------------------------- callers
def call_openai(model, system, user, search):
    c = OpenAI(api_key=os.environ["OPENAI_API_KEY"], timeout=600.0)
    kw = {"model": model, "input": f"[System instructions]\n{system}\n\n[User]\n{user}"}
    if search:
        kw["tools"] = OPENAI_TOOLS
        kw["include"] = ["web_search_call.action.sources"]
    t0 = time.perf_counter()
    r = c.responses.create(**kw)
    out = {"text": (r.output_text or "").strip(), "latency_s": time.perf_counter() - t0, "model_returned": r.model,
           "usage": _dump(r.usage), "raw": _dump(r), "queries": [], "retrieved": [], "cited": [], "n_search_calls": 0}
    for it in r.output:
        if it.type == "web_search_call":
            out["n_search_calls"] += 1
            a = getattr(it, "action", None)
            if a is not None:
                q = getattr(a, "query", None) or getattr(a, "queries", None)
                if q:
                    out["queries"] += q if isinstance(q, list) else [q]
                for s in getattr(a, "sources", None) or []:
                    out["retrieved"].append(_src(getattr(s, "url", None), getattr(s, "title", None)))
        elif it.type == "message":
            for blk in it.content:
                for an in getattr(blk, "annotations", None) or []:
                    if getattr(an, "type", "") == "url_citation":
                        out["cited"].append(_src(an.url, getattr(an, "title", None)))
    return out


def call_anthropic(model, system, user, search):
    c = anthropic.Anthropic(api_key=os.environ["ANTHROPIC_API_KEY"])
    kw = dict(model=model, max_tokens=32000, system=system, messages=[{"role": "user", "content": user}])
    if search:
        kw["tools"] = ANTHROPIC_TOOLS
    t0 = time.perf_counter()
    with c.messages.stream(**kw) as s:
        m = s.get_final_message()
    text = ""
    out = {"latency_s": time.perf_counter() - t0, "model_returned": m.model, "usage": _dump(m.usage), "raw": _dump(m),
           "queries": [], "retrieved": [], "cited": [], "n_search_calls": 0}
    for b in m.content:  # the last text block is the answer
        if getattr(b, "text", None):
            text = b.text
        if b.type == "server_tool_use":
            out["n_search_calls"] += 1
            q = (getattr(b, "input", None) or {}).get("query")
            if q:
                out["queries"].append(q)
        elif b.type == "web_search_tool_result":
            cont = b.content
            if isinstance(cont, list):
                for r in cont:
                    out["retrieved"].append(_src(getattr(r, "url", None), getattr(r, "title", None), page_age=getattr(r, "page_age", None)))
            else:
                out["search_error"] = _dump(cont)
        for cit in getattr(b, "citations", None) or []:
            out["cited"].append(_src(getattr(cit, "url", None), getattr(cit, "title", None)))
    out["text"] = text.strip() or str(m.content[-1]).strip()
    return out


def call_gemini(model, system, user, search):
    c = genai.Client(api_key=os.environ["GOOGLE_API_KEY"])
    kw = dict(system_instruction=system)
    if search:
        kw["tools"] = [types.Tool(google_search=types.GoogleSearch())]
    cfg = types.GenerateContentConfig(**kw)
    t0 = time.perf_counter()
    for attempt in range(1, 7):
        try:
            r = c.models.generate_content(model=model, contents=user, config=cfg)
            break
        except Exception as e:
            if attempt < 6 and any(s in str(e).lower() for s in ("503", "unavailable", "429", "resource exhausted")):
                time.sleep(min(120, 8 * attempt))
            else:
                raise
    out = {"text": (r.text or "").strip(), "latency_s": time.perf_counter() - t0, "model_returned": getattr(r, "model_version", None),
           "usage": _dump(r.usage_metadata), "raw": _dump(r), "queries": [], "retrieved": [], "cited": [], "n_search_calls": 0}
    gm = r.candidates[0].grounding_metadata if r.candidates else None
    if gm is not None:
        out["queries"] = list(gm.web_search_queries or [])
        out["n_search_calls"] = len(out["queries"])
        chunks = gm.grounding_chunks or []
        for ch in chunks:
            w = getattr(ch, "web", None)
            out["retrieved"].append(_src(getattr(w, "uri", None), getattr(w, "title", None)))
        used = sorted({i for sp in (gm.grounding_supports or []) for i in (sp.grounding_chunk_indices or [])})
        out["cited"] = [out["retrieved"][i] for i in used if i < len(out["retrieved"])]
    return out


def call_deepseek(model, system, user, search):
    c = OpenAI(api_key=os.environ["DEEPSEEK_API_KEY"], base_url="https://api.deepseek.com/v1", timeout=180.0)
    t0 = time.perf_counter()
    r = c.chat.completions.create(model=model, messages=[{"role": "system", "content": system}, {"role": "user", "content": user}],
                                  response_format={"type": "json_object"}, stream=False)
    return {"text": (r.choices[0].message.content or "").strip(), "latency_s": time.perf_counter() - t0, "model_returned": r.model,
            "usage": _dump(r.usage), "raw": _dump(r), "queries": [], "retrieved": [], "cited": [], "n_search_calls": 0}


CALLERS = {"openai": call_openai, "anthropic": call_anthropic, "gemini": call_gemini, "deepseek": call_deepseek}


def run_call(model, task, x, search, system_override=None, user_override=None):
    """Run one generation call and return its record; errors are stored in the record."""
    provider = MODELS[model]
    system = system_override if system_override is not None else TASKS[task][0]
    user = user_override if user_override is not None else build_prompt(task, x)
    use_search = bool(search) and provider in SEARCH_CAPABLE
    rec = {"model": model, "provider": provider, "task": task, "input": x, "search": use_search, "system": system, "user": user,
           "params": {"temperature": "provider default (not set)", "reasoning": "provider default (not set)",
                      "max_tokens": 32000 if provider == "anthropic" else "provider default"}}
    try:
        rec.update(CALLERS[provider](model, system, user, use_search))
        rec["parse_ok"], rec["items"] = parse_items(task, rec["text"])
        rec["error"] = None
    except Exception as e:
        rec.update({"error": f"{type(e).__name__}: {str(e)[:500]}", "text": "", "items": [], "parse_ok": False,
                    "queries": [], "retrieved": [], "cited": [], "n_search_calls": 0, "usage": None, "raw": None, "latency_s": None})
    return rec
