#!/bin/bash
TOK=$(cat /tmp/tok.txt)
BASE="$TENSOR_API_BASE"
# discover all API paths from openapi
curl -s "$BASE/openapi.json" -H "Authorization: Bearer $TOK" -o /tmp/oa.json
python3 - <<'PY'
import json
try:
    d=json.load(open('/tmp/oa.json'))
    paths=list(d.get('paths',{}).keys())
    print("TOTAL_PATHS",len(paths))
    for p in paths:
        if any(k in p.lower() for k in ('bench','matur','verdict','report','mission','ledger','gate')):
            print(p)
except Exception as e:
    print("ERR",e)
    print(open('/tmp/oa.json').read()[:300])
PY
