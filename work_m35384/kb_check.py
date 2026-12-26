import json, os, urllib.request

base = os.environ["TENSOR_API_BASE"]
token = open("/tmp/tok_m35384").read().strip()

def get(path):
    req = urllib.request.Request(base + path, headers={"Authorization": "Bearer " + token})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)

data = get("/tensor/negative-knowledge?keywords=TensorCAD")
for it in data.get("items", []):
    if "TensorCAD" in (it.get("domain_tags") or []):
        print("==", it.get("entry_id"))
        print("title:", it.get("title"))
        print("hypothesis:", (it.get("hypothesis") or "")[:300])
        print("failure_reason:", (it.get("failure_reason") or "")[:300])
        print()
