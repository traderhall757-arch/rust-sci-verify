import json, sys
from collections import Counter
from pathlib import Path

art = Path(sys.argv[1])
old = {}
for o in json.loads(next(art.glob("old-outcomes/**/outcomes.json")).read_text())["outcomes"]:
    if isinstance(o["scenario"], dict):
        name = o["scenario"]["Mutant"]["name"]
        assert name not in old
        old[name] = o["summary"]
new, secs = {}, []
for f in sorted(art.glob("mutants-shard-*/*.json")):
    s = json.loads(f.read_text())
    assert not set(new) & set(s["mutants"])
    new |= s["mutants"]
    secs.append((s["shard"], len(s["mutants"]), [(p["baseline_secs"], p["secs"]) for p in s["passes"]]))
planned = {m["name"] for m in json.loads((art / "mutants-planned/plan.json").read_text())["mutants"]}
print("old", len(old), Counter(old.values()))
print("new", len(new), Counter(new.values()), "planned", len(planned))
print("same names:", set(old) == set(new) == planned)
print("pairs (old, new):", Counter((old.get(n), new.get(n)) for n in set(old) | set(new)))
for n in sorted(set(old) | set(new)):
    if old.get(n) != new.get(n):
        print("DIFFERS", old.get(n), new.get(n), n)
for s in secs:
    print(s)
