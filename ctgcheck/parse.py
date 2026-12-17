"""flatten raw api pages into one row per posted statistical analysis

usage: python -m ctgcheck.parse data/raw data/analyses.csv.gz
"""
import glob
import gzip
import json
import sys

import pandas as pd

A_FIELDS = [
    "nonInferiorityType", "pValue", "pValueComment", "statisticalMethod", "statisticalComment",
    "paramType", "paramValue", "ciPctValue", "ciNumSides", "ciLowerLimit", "ciUpperLimit",
    "dispersionType", "dispersionValue", "estimateComment", "groupDescription",
]


def rows(study):
    p = study.get("protocolSection", {})
    st = p.get("statusModule", {})
    dm = p.get("designModule", {})
    base = {
        "nct": p.get("identificationModule", {}).get("nctId"),
        "sponsor": p.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name"),
        "sponsor_class": p.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("class"),
        "phases": "|".join(dm.get("phases", [])),
        "study_type": dm.get("studyType"),
        "allocation": dm.get("designInfo", {}).get("allocation"),
        "results_posted": st.get("resultsFirstPostDateStruct", {}).get("date"),
        "primary_completion": st.get("primaryCompletionDateStruct", {}).get("date"),
    }
    oms = study.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", [])
    for oi, om in enumerate(oms):
        counts = {}
        if om.get("denoms"):
            for c in om["denoms"][0].get("counts", []):
                try:
                    counts[c["groupId"]] = int(c["value"])
                except (KeyError, ValueError):
                    pass
        for ai, a in enumerate(om.get("analyses", [])):
            gids = a.get("groupIds", [])
            n = sum(counts[g] for g in gids) if gids and all(g in counts for g in gids) else None
            r = dict(base, outcome_idx=oi, analysis_idx=ai, outcome_type=om.get("type"),
                     outcome_title=om.get("title"), measure_param=om.get("paramType"),
                     n_groups=len(gids), n_total=n)
            for k in A_FIELDS:
                r[k] = a.get(k)
            yield r


def parse(raw_dir, out_path):
    out, n_studies, n_with = [], 0, 0
    for path in sorted(glob.glob(raw_dir + "/page_*.json.gz")):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            for s in json.load(f):
                n_studies += 1
                rs = list(rows(s))
                n_with += bool(rs)
                out.extend(rs)
    df = pd.DataFrame(out)
    df.to_csv(out_path, index=False)
    print("studies", n_studies, "with analyses", n_with, "analyses", len(df))
    return df


if __name__ == "__main__":
    parse(sys.argv[1], sys.argv[2])
