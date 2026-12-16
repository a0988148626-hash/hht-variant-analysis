"""One-command ClinVar refresh check for the 4 HHT genes (written 2026-12-10).
1. Reads the ClinVar release date of the local copy (data/clinvar_hht_genes.json).
2. Lists NCBI ClinVar records changed after it (clinvar_diff_ncbi.py), re-runs the pipeline in a temp copy (refresh_rerun.py).
3. Prints how many of the 64 consensus variants would change. Does NOT overwrite data/ : adopting the result is a manual decision
   (back up data/v3 v4 consensus first, then copy the refresh_<date>/ files over, as done on 2026-12-09).
Usage: python -I run_refresh.py <HHT_work dir>"""
import csv, datetime, json, subprocess, sys
from pathlib import Path
W = Path(sys.argv[1]); S = W/"scripts"
rel = json.load(open(W/"data"/"clinvar_hht_genes.json"))["ENG"]["clinvar_release_date"]
start = (datetime.date.fromisoformat(rel)+datetime.timedelta(days=1)).strftime("%Y/%m/%d"); end = datetime.date.today().strftime("%Y/%m/%d")
tag = "refresh_"+end.replace("/", "-")
for cmd in (["clinvar_diff_ncbi.py", start, end], ["refresh_rerun.py", tag]):
    a = [str(W)] + cmd[1:] if cmd[0] == "clinvar_diff_ncbi.py" else [str(W), tag]
    subprocess.run([sys.executable, "-I", str(S/cmd[0])] + a, check=True)
rd = lambda p: {(r["gene"], r["variant_id"]) for r in csv.DictReader(open(p, encoding="utf-8-sig"))}
old = rd(W/"data"/"consensus"/"Aim1_priority_batch_consensus.csv"); new = rd(W/"data"/tag/"consensus"/"Aim1_priority_batch_consensus.csv")
print(f"ClinVar copy {rel} -> changes {start}..{end}: consensus kept {len(old & new)}/64, replaced {len(old - new)}. Results in data/{tag}/")
