#!/bin/bash
TOK=$(cat /tmp/tok.txt)
BASE="$TENSOR_API_BASE"
for p in \
  "tensor/benchmark/cases?anchor_slug=FEAT-LBM-VERIFY-BENCH" \
  "tensor/benchmarks?anchor_slug=FEAT-LBM-VERIFY-BENCH" \
  "tensor/benchmark-cases?anchor_slug=FEAT-LBM-VERIFY-BENCH" \
  "tensor/feature-ledger?slug=FEAT-LBM-VERIFY-BENCH" \
  "tensor/feature-ledger/FEAT-LBM-VERIFY-BENCH" \
  "tensor/maturity-verdicts?scope=m17023" \
  "tensor/maturity/verdicts?scope=m17023" \
  "tensor/gate/maturity?mission_id=17023" ; do
  code=$(curl -s -o /tmp/o.json -w "%{http_code}" "$BASE/$p" -H "Authorization: Bearer $TOK")
  echo "[$code] $p"
  head -c 250 /tmp/o.json | tr -cd '\11\12\15\40-\176'; echo
done
