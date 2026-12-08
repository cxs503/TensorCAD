import json, os, urllib.request

base = os.environ["TENSOR_API_BASE"]
user = os.environ["TENSOR_AGENT_USER"]
pw = os.environ["TENSOR_AGENT_PASS"]

def post(path, payload):
    req = urllib.request.Request(
        base + path,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)

def get(path, token):
    req = urllib.request.Request(base + path, headers={"Authorization": "Bearer " + token})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)

login = post("/auth/login", {"username": user, "password": pw})
token = login.get("access_token") or login.get("token") or ""
open("/tmp/tok_m30841", "w").write(token)
print("login ok, token_len", len(token))

for path in [
    "/tensor/knowledge_base?keywords=TensorCAD",
    "/tensor/negative_knowledge_ledger?keywords=TensorCAD",
    "/tensor/oss_solutions?keywords=TensorCAD",
]:
    try:
        data = get(path, token)
        s = json.dumps(data, ensure_ascii=False)
        print("==", path, "->", s[:800])
    except Exception as e:
        print("==", path, "-> ERROR", e)
