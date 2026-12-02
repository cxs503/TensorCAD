#!/bin/bash
TOK=$(cat /tmp/tok.txt)
BASE="$TENSOR_API_BASE"
curl -s "$BASE/tensor/reports/16035" -H "Authorization: Bearer $TOK" -o /tmp/rep16035.json
python3 - <<'PY'
import json
d=json.load(open('/tmp/rep16035.json'))
md=d.get('markdown','') or ''
print("MD_LEN",len(md))
print(md[:4000])
PY
