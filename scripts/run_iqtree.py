"""Step 6: maximum-likelihood tree with IQ-TREE 2 via piqtree (official IQ-TREE Python bindings).

1. ModelFinder (IQ-TREE's own, called through piqtree's raw interface) picks the best model by BIC.
2. ML tree with that model + 1000 ultrafast bootstraps (UFBoot) + 1000 SH-aLRT replicates.
Command-line equivalent:
    iqtree2 -s alignment/rhd_trimmed.fasta -m MFP -B 1000 -alrt 1000 --seed 1 --prefix phylogeny/rhd_tree
The tree is unrooted; it is rooted on the NFAT outgroup clade when plotted (scripts/plot_tree.py).
Usage: python scripts/run_iqtree.py <alignment> <out_prefix>
"""
import sys, json, yaml, cogent3, piqtree
from piqtree.iqtree._model_finder import iq_model_finder
aln_path, prefix = sys.argv[1], sys.argv[2]
SEED = 1
aln = cogent3.load_aligned_seqs(aln_path, moltype="protein", format_name="fasta")
names = aln.names
seqs = [str(s) for s in aln.iter_seqs(names)]
import os
mf_json = prefix + ".modelfinder.json"
if os.path.exists(mf_json):  # reuse an earlier ModelFinder run for this prefix
    best = json.load(open(mf_json))["modelfinder_best"]
else:
  raw = yaml.safe_load(iq_model_finder(names=names, seqs=seqs, rand_seed=SEED, model_set="",
                                     freq_set="", rate_set="", num_threads=1, other_options=""))
  best = {k: raw[k] for k in ("best_model_BIC", "best_model_AIC", "best_model_AICc")}
  json.dump({"modelfinder_best": best, "modelfinder_table": {k: v for k, v in raw.items() if not k.startswith("best")}},
            open(mf_json, "w"), indent=1, default=str)
print("ModelFinder:", best)

# piqtree's model parser expects 'Q.insect' (IQ-TREE prints 'Q.INSECT'); normalise the case.
model = best["best_model_BIC"].replace("Q.INSECT", "Q.insect")
# Call IQ-TREE through piqtree's raw interface so the Newick string (with SH-aLRT/UFBoot labels)
# is saved exactly as IQ-TREE wrote it.
from piqtree.iqtree._tree import iq_build_tree
raw_out = iq_build_tree(names=names, seqs=seqs, model=model, rand_seed=SEED,
                        bootstrap_replicates=1000, num_threads=1, other_options="-alrt 1000")
open(prefix + ".iqtree_raw.yaml", "w").write(raw_out)
res = yaml.safe_load(raw_out)
import re
# IQ-TREE's raw output labels tips by their index in `names`; put the sequence names back.
nwk = re.sub(r"([(,])(\d+):", lambda m: f"{m.group(1)}{names[int(m.group(2))]}:", str(res["PhyloTree"]["newick"]).strip())
open(prefix + ".treefile", "w").write(nwk + "\n")
info = {"piqtree_version": piqtree.__version__, "model_used": model,
        "best_candidate_lnL": max(float(v.split(" ")[0]) for v in res["CandidateSet"].values()),
        "raw_keys": sorted(res.keys()), "seed": SEED, "alignment": aln_path, "n_seqs": aln.num_seqs,
        "n_sites": len(aln), "support": "node labels = SH-aLRT/UFBoot (1000 replicates each)"}
json.dump(info, open(prefix + ".info.json", "w"), indent=1, default=str)
print(json.dumps(info, indent=1, default=str))
