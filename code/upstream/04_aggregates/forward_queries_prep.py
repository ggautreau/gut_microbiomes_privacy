#!/usr/bin/env python3
"""Prepares the Nielsen queries of the subject identifiers that Nielsen 2014 and Li 2014 both carry and that are not those of a Nielsen donor (panel B of Supplementary Fig. 2).

    python3 -I forward_queries_prep.py          # no network, from the root of the package; writes local/nielsen_li_validation/forward/prep.json

Nielsen and Li carry the same subject identifier for 44 patients. For 35 of them Nielsen holds two stool samples: they are donors of Nielsen, and the main analysis queries the index with their
last sample (local/adultes_data_v2/results.jsonl). The 9 others have one stool sample in Nielsen. Its query is the largest indexed run of the sample (bases, ENA), which is the rule of the queries of
the donors: the script first finds the queried run of each of the 78 Nielsen donors again with that rule.
Output: for each of these 9 identifiers, the run to query, the curated subject and sample identifiers, the layout of the run and its bases.
"""
import collections, csv, gzip, json, os

P = "local"
DATA = f"{P}/adultes_data_v2"
CRO = f"{P}/crocodeel_valles/matrices"
ENA = f"{P}/nielsen_li_validation/ena_PRJEB1220.tsv"
OUT = f"{P}/nielsen_li_validation/forward/prep.json"
ST = {"N": "NielsenHB_2014", "L": "LiJ_2014"}

meta = {t: [m for m in csv.DictReader(open(f"{CRO}/{st}.metadata.tsv"), delimiter="\t") if m["body_site"] == "stool" and m["subject_id"]] for t, st in ST.items()}
subj_of = {t: {m["sample_id"]: m["subject_id"] for m in meta[t]} for t in ST}
bs_runs = json.load(open(f"{DATA}/biosample_runs.json")); cs = json.load(open(f"{DATA}/curated_sample_biosample.json"))
runs_of = collections.defaultdict(list)
for run, v in bs_runs.items():
    runs_of[v["biosample"]].append(run)
index = set(gzip.open(f"{DATA}/logan_index_ids.txt.gz", "rt").read().split())
ena = {r["run_accession"]: r for r in csv.DictReader(open(ENA), delimiter="\t")}


def query_run(sample):
    """The largest indexed run of a curated Nielsen sample (bases; the accession breaks a tie)."""
    return max((r for r in runs_of[cs[f"{ST['N']}|{sample}"]] if r in index), key=lambda r: (int(ena[r]["base_count"]), r))


# the rule gives the queried run of every Nielsen donor of the main analysis
sample_of_run = {r: sample for sample in subj_of["N"] for r in runs_of.get(cs.get(f"{ST['N']}|{sample}"), [])}
donors = {}
for line in open(f"{DATA}/results.jsonl"):
    try:
        q = json.loads(line)
    except Exception:
        continue
    if "results" in q and q["study"] == ST["N"]:
        donors[q["subject"]] = q["run"]
assert len(donors) == 78 and all(run == query_run(sample_of_run[run]) for run in donors.values()), "the queried run of a Nielsen donor is not the largest indexed run of its sample"

n_per = collections.Counter(subj_of["N"].values())
shared = set(subj_of["N"].values()) & set(subj_of["L"].values())
single = sorted(s for s in shared if n_per[s] == 1)
assert len(shared) == 44 and not set(single) & set(donors) and set(single) | (shared & set(donors)) == shared, "every shared identifier is that of a Nielsen donor or has one Nielsen sample"
q = []
for subject in single:
    sample = next(s for s, x in subj_of["N"].items() if x == subject)
    run = query_run(sample)
    q.append(dict(run=run, subject=subject, sample=sample, layout=ena[run]["library_layout"], bases=int(ena[run]["base_count"])))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
json.dump(dict(q=q), open(OUT, "w"), indent=1)
print(len(q), "queries prepared;", len(donors), "queried runs of the Nielsen donors found again with the same rule")
