#!/bin/bash
TOK=$(cat /tmp/tok.txt)
BASE="$TENSOR_API_BASE"
echo "=== openapi paths (bench/maturity/verdict/report/mission) ==="
curl -s "$BASE/openapi.json" -H "Authorization: Bearer $TOK" | python3 -c 'import sys,json
d=json.load(sys.stdin)
for p in d.get("paths",{}):
    if any(k in p.lower() for k in ("bench","maturity","verdict","report","mission")):
        print(p)' 2>&1 | head -50
