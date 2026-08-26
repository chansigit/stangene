#!/bin/bash
#SBATCH -p normal
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8GB
#SBATCH --job-name=stangene-rebuild
#SBATCH --output=/scratch/users/chensj16/projects/stangene/rebuild_refs_%j.out

set -e
cd /scratch/users/chensj16/projects/stangene
pip install -e . -q 2>&1
python - <<'PYEOF'
import stangene
for sp in ["human", "mouse", "rat", "c_elegans",
           "cynomolgus", "rhesus", "marmoset", "mouse_lemur"]:
    print(f"Building {sp}...", flush=True)
    stangene.build_reference(sp, force=True)
    print(f"  done", flush=True)
print("ALL BUILDS COMPLETE")
PYEOF
