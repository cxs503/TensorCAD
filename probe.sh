#!/bin/bash
TOK=$(cat /tmp/tok.txt)
BASE="$TENSOR_API_BASE"
for p in "openapi.json" "tensor/benchmark-cases" "tensor/benchmark_cases" "tensor/maturity-verdicts" "tensor/reports?mission_id=17023"; do
  code=$(curl -s -o /tmp/out.json -w "%{http_code}" "$BASE/$p" -H "Authorization: Bearer $TOK")
  echo "[$code] $p"
  head -c 300 /tmp/out.json | tr -cd '\11\12\15\40-\176'; echo
done
