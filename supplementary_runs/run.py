"""Run the supplementary experiments: repeated zero-shot runs, search off and few-shot prompting.

    python run.py --models gpt-5.5 claude-sonnet-4-6 --configs baseline_r1 search_off fewshot
"""
import argparse
import json
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import generate as g

HERE = Path(__file__).parent
RUNS = HERE / "runs"
INPUTS = json.loads((HERE / "inputs.json").read_text())["test_inputs"]
CONFIGS = {"baseline_r1": dict(search=True, fewshot=False, run=1), "baseline_r2": dict(search=True, fewshot=False, run=2),
           "baseline_r3": dict(search=True, fewshot=False, run=3), "search_off": dict(search=False, fewshot=False, run=1),
           "fewshot": dict(search=True, fewshot=True, run=1)}


def fewshot_user(task, x, shots):
    parts = ["Here are worked examples of the required answer format and level of evidence. Answer the final question in the same JSON format.\n"]
    for i, s in enumerate(shots, 1):
        parts.append(f"Example {i}\nQuestion:\n{g.build_prompt(task, s['input'])}\nAnswer:\n{json.dumps(s['answer'], ensure_ascii=False)}\n")
    parts.append("Now the actual question.\n\nQuestion:\n" + g.build_prompt(task, x))
    return "\n".join(parts)


def path_for(model, cfg, task, x):
    return RUNS / model / f"{cfg}__{task}__{x.replace(' ', '_').replace('/', '_')}.json"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", nargs="+", required=True)
    ap.add_argument("--configs", nargs="+", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    fs = json.loads((HERE / "fewshot.json").read_text()) if "fewshot" in a.configs else None
    jobs = []
    for m in a.models:
        for c in a.configs:
            if c == "search_off" and g.MODELS[m] not in g.SEARCH_CAPABLE:
                continue
            for t, xs in INPUTS.items():
                for x in xs:
                    jobs.append((m, c, t, x))
    todo = []
    for j in jobs:
        p = path_for(*[j[0], j[1], j[2], j[3]])
        if p.exists() and json.loads(p.read_text()).get("error") is None:
            continue
        todo.append(j)
    print(f"{len(jobs)} jobs, {len(jobs) - len(todo)} already done, {len(todo)} to run", flush=True)
    if a.dry:
        return
    lock = threading.Lock()
    stats = {"ok": 0, "err": 0}

    def run(j):
        m, c, t, x = j
        conf = CONFIGS[c]
        user = fewshot_user(t, x, fs[t]["shots"]) if conf["fewshot"] else None
        rec = g.run_call(m, t, x, conf["search"], user_override=user)
        rec.update({"config": c, "run": conf["run"], "fewshot": conf["fewshot"]})
        p = path_for(m, c, t, x)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(rec, ensure_ascii=False, indent=1, default=str))
        with lock:
            stats["err" if rec["error"] else "ok"] += 1
            if rec["error"]:
                print("ERR", m, c, t, x, rec["error"][:160], flush=True)
            elif (stats["ok"] % 10) == 0:
                print(f"  {stats['ok']} ok / {stats['err']} err", flush=True)

    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        list(ex.map(run, todo))
    print("done:", stats, flush=True)


if __name__ == "__main__":
    main()
