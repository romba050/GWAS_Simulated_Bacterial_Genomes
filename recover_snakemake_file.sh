#!/usr/bin/bash

set -x
 
cd pipeline/.snakemake
for f in shellcmd_tracking/*; do
  name=$(basename "$f")
  echo "OUTPUT: $(printf '%s' "$name" | base64 -D 2>/dev/null || printf '%s' "$name" | base64 -d)"
  echo "  RULE : $(cat "rule_tracking/$name" 2>/dev/null)"
  echo "  CMD  : $(cat "$f")"
  echo
done
