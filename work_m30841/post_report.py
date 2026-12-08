import json, os, urllib.request

base = os.environ["TENSOR_API_BASE"]
token = open("/tmp/tok_m30841").read().strip()
payload = open("/tmp/report_m30841.json", "rb").read()
req = urllib.request.Request(
    base + "/tensor/reports",
    data=payload,
    headers={"Authorization": "Bearer " + token, "Content-Type": "application/json"},
    method="POST",
)
with urllib.request.urlopen(req, timeout=60) as r:
    body = r.read().decode()
    print("status", r.status)
    print(body[:500])
