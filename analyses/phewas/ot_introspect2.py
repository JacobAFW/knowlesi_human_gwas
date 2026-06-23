#!/usr/bin/env python3
"""Introspect Variant, CredibleSet, Study and Studies fields."""
import urllib.request, json
URL = "https://api.platform.opentargets.org/api/v4/graphql"

def fetch_type(name):
    q = """
    query T($n: String!) {
      __type(name: $n) {
        name kind
        fields {
          name description
          args { name type { kind name ofType { kind name ofType { kind name } } } }
          type { kind name ofType { kind name ofType { kind name ofType { kind name } } } }
        }
      }
    }
    """
    body = json.dumps({"query": q, "variables": {"n": name}}).encode()
    req = urllib.request.Request(URL, data=body, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())["data"]["__type"]

def type_str(t):
    if t is None: return ""
    if t.get("kind") == "NON_NULL":
        return type_str(t.get("ofType")) + "!"
    if t.get("kind") == "LIST":
        return "[" + type_str(t.get("ofType")) + "]"
    return t.get("name") or t.get("kind") or "?"

for name in ["Variant", "CredibleSet", "Study", "CredibleSets", "Studies", "L2GPrediction", "L2GPredictions"]:
    t = fetch_type(name)
    if not t:
        print(f"## {name} -- NOT FOUND"); continue
    print(f"## {name} ({t['kind']})")
    for f in t.get("fields") or []:
        args = ", ".join(f"{a['name']}: {type_str(a['type'])}" for a in f.get("args") or [])
        ret = type_str(f["type"])
        desc = (f.get("description") or "").replace("\n", " ")[:120]
        print(f"  {f['name']}({args}) -> {ret}     # {desc}")
    print()
