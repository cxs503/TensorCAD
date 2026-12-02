#!/bin/bash
TOK=$(cat /tmp/tok.txt)
BASE="$TENSOR_API_BASE"
curl -s "$BASE/tensor/reports?mission_id=17023" -H "Authorization: Bearer $TOK" -o /tmp/reports.json
python3 - <<'PY'
import json
d=json.load(open('/tmp/reports.json'))
items=d.get('items',d if isinstance(d,list) else [])
print("N_REPORTS",len(items))
for it in items:
    print("ID",it.get('id'),"| title:",it.get('title'))
    print("  scenario_key:",it.get('scenario_key'),"| mission_id:",it.get('mission_id'))
    md=it.get('markdown','') or ''
    print("  md_len:",len(md))
    print("  ---MD HEAD---")
    print(md[:1500])
    print("  ---END---")
PY
