import json, os, urllib.request

base = os.environ["TENSOR_API_BASE"]
token = open("/tmp/tok_m30841").read().strip()

def get(path):
    req = urllib.request.Request(base + path, headers={"Authorization": "Bearer " + token})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)

paths = [
    "/tensor/knowledge?keywords=TensorCAD",
    "/tensor/knowledge?query=TensorCAD",
    "/tensor/knowledge_base/search?keywords=TensorCAD",
    "/tensor/negative_knowledge?keywords=TensorCAD",
    "/tensor/oss?keywords=TensorCAD",
    "/tensor/oss_solutions/search?keywords=TensorCAD",
    "/tensor/feature_ledger?keywords=TensorCAD",
    "/tensor/missions/30841",
]
for p in paths:
    try:
        data = get(p)
        s = json.dumps(data, ensure_ascii=False)
        print("OK ", p, "->", s[:400])
    except Exception as e:
        print("ERR", p, "->", e)
