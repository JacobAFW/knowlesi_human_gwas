#!/usr/bin/env python3
"""Introspect Open Targets Platform GraphQL: list root Query fields with arg + return types,
focusing on variant/study/credibleSet (post 2025-07 merge)."""
import urllib.request, json, sys

URL = "https://api.platform.opentargets.org/api/v4/graphql"
Q = """
query I {
  __schema {
    queryType {
      fields {
        name
        description
        args { name type { kind name ofType { kind name ofType { kind name } } } }
        type { kind name ofType { kind name ofType { kind name } } }
      }
    }
  }
}
"""

def post(query, variables=None):
    body = json.dumps({"query": query, "variables": variables or {}}).encode()
    req = urllib.request.Request(URL, data=body,
        headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())

def type_str(t):
    if t is None: return ""
    if t.get("kind") == "NON_NULL":
        return type_str(t.get("ofType")) + "!"
    if t.get("kind") == "LIST":
        return "[" + type_str(t.get("ofType")) + "]"
    return t.get("name") or t.get("kind") or "?"

def main():
    d = post(Q)
    fields = d["data"]["__schema"]["queryType"]["fields"]
    interesting = {"variant", "variants", "search", "study", "studies", "credibleSet", "credibleSets",
                   "target", "disease", "genes", "geneInfo"}
    for f in fields:
        if f["name"] in interesting or any(x in f["name"].lower() for x in ["variant","study","credible","colo"]):
            args = ", ".join(f"{a['name']}: {type_str(a['type'])}" for a in f["args"])
            print(f"{f['name']}({args}) -> {type_str(f['type'])}")
            if f.get("description"):
                print("   #", f["description"][:200])

if __name__ == "__main__":
    main()
