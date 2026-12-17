"""download every study with posted results from ClinicalTrials.gov API v2

keeps only fields the audit needs, one gzip json per page, resumable
usage: python -m ctgcheck.fetch data/raw
"""
import gzip
import json
import sys
import time
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

URL = "https://clinicaltrials.gov/api/v2/studies"
OM = "resultsSection.outcomeMeasuresModule.outcomeMeasures."
FIELDS = ",".join([
    "protocolSection.identificationModule.nctId",
    "protocolSection.sponsorCollaboratorsModule.leadSponsor",
    "protocolSection.designModule.phases",
    "protocolSection.designModule.studyType",
    "protocolSection.designModule.designInfo.allocation",
    "protocolSection.statusModule.resultsFirstPostDateStruct",
    "protocolSection.statusModule.primaryCompletionDateStruct",
    OM + "type", OM + "title", OM + "paramType", OM + "denoms", OM + "analyses",
])


def fetch(out_dir, page_size=1000):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    state = out / "state.json"
    st = json.loads(state.read_text()) if state.exists() else {"page": 0, "token": None, "done": False}
    s = requests.Session()
    s.headers["User-Agent"] = "ctgcheck/0.1 (research script)"
    retry = Retry(total=8, backoff_factor=2, status_forcelist=[429, 500, 502, 503, 504])
    s.mount("https://", HTTPAdapter(max_retries=retry))
    while not st["done"]:
        params = {"filter.advanced": "AREA[HasResults]true", "pageSize": page_size, "fields": FIELDS}
        if st["token"]:
            params["pageToken"] = st["token"]
        elif st["page"] == 0:
            params["countTotal"] = "true"
        r = s.get(URL, params=params, timeout=180)
        r.raise_for_status()
        d = r.json()
        with gzip.open(out / ("page_%04d.json.gz" % st["page"]), "wt", encoding="utf-8") as f:
            json.dump(d["studies"], f)
        if "totalCount" in d:
            st["total"] = d["totalCount"]
        st["page"] += 1
        st["token"] = d.get("nextPageToken")
        st["done"] = st["token"] is None
        st["fetched_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        state.write_text(json.dumps(st))
        print("page", st["page"], "studies", len(d["studies"]), flush=True)
        time.sleep(0.5)
    print("done", st)


if __name__ == "__main__":
    fetch(sys.argv[1] if len(sys.argv) > 1 else "data/raw")
