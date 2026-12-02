#!/bin/bash
# audit helper: login + fetch m17023 mission + reports + benchmark cases
BASE="$TENSOR_API_BASE"
U="$TENSOR_AGENT_USER"
P="$TENSOR_AGENT_PASS"
TOK=$(curl -s -X POST "$BASE/auth/login" -H 'Content-Type: application/json' \
  -d "{\"username\":\"$U\",\"password\":\"$P\"}" | python3 -c 'import sys,json;print(json.load(sys.stdin).get("access_token",""))')
echo "TOKEN_LEN=${#TOK}"
echo "$TOK" > /tmp/tok.txt
echo "=== MISSION 17023 ==="
curl -s "$BASE/tensor/missions/17023" -H "Authorization: Bearer $TOK" | python3 -m json.tool 2>/dev/null | head -100
echo "=== BENCHMARK CASES (FEAT-LBM-VERIFY-BENCH) ==="
curl -s "$BASE/tensor/benchmark-cases?anchor_slug=FEAT-LBM-VERIFY-BENCH" -H "Authorization: Bearer $TOK" | python3 -m json.tool 2>/dev/null | head -100
