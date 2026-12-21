"""Independent public cohorts for the SRSF2 sub-characterisation (Supplementary Methods S-M17).

Downloads two public cBioPortal studies and writes flat tables used by 06_public_validation.R:
  mds_mskcc_2020   MDS, CMML, AML and MPN sequenced at Memorial Sloan Kettering; diagnosis detail, variant allele
                   fractions for a subset; no survival.
  aml_ohsu_2022    Beat AML; variant allele fractions for every call, overall survival, diagnosis at acquisition.

Usage: python3 analyses/srsf2_dominant/05_public_validation.py <repository root> [--offline]
Writes data/public_vaf/<study>_{mutations,clinical}.csv and keeps the downloaded JSON next to them.
"""
import collections, csv, json, pathlib, sys, urllib.request

API = "https://www.cbioportal.org/api"
STUDIES = ["mds_mskcc_2020", "aml_ohsu_2022"]
SKIP_TYPES = {"Silent", "Intron", "5'Flank", "3'Flank", "5'UTR", "3'UTR", "Splice_Region", "RNA", "IGR"}
ATTRS = {"CANCER_TYPE", "CANCER_TYPE_DETAILED", "DETAILED_CANCER_TYPE", "ONCOTREE_CODE", "SEX", "OS_MONTHS",
         "OS_STATUS", "AGE_AT_DIAGNOSIS", "AGE_AT_SPECIMEN_ACQUISITION", "SPECIFIC_DX_AT_ACQUISITION_MDSMPN",
         "SPECIFIC_DX_AT_INCLUSION", "DX_AT_INCLUSION", "IS_DENOVO", "IS_RELAPSE", "PRIOR_MDS", "PRIOR_MDS_MPN",
         "ELN2017", "KARYOTYPE", "TIME_OF_SAMPLE_COLLECTION_RELATIVE_TO_INCLUSION", "SPECIMEN_TYPE"}


def post(url, body):
    req = urllib.request.Request(url, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=600) as r:
        return json.load(r)


def download(root, offline=False):
    out = pathlib.Path(root) / "data" / "public_vaf"
    out.mkdir(parents=True, exist_ok=True)
    for s in STUDIES:
        f = out / f"{s}_mutations.json"
        if not f.exists() and not offline:
            print("downloading mutations", s, flush=True)
            f.write_text(json.dumps(post(f"{API}/molecular-profiles/{s}_mutations/mutations/fetch?projection=DETAILED",
                                         {"sampleListId": f"{s}_all"})))
        for level in ("SAMPLE", "PATIENT"):
            g = out / f"{s}_clinical_{level.lower()}.json"
            if not g.exists() and not offline:
                print("downloading clinical", s, level, flush=True)
                g.write_text(json.dumps(post(f"{API}/studies/{s}/clinical-data/fetch?clinicalDataType={level}&projection=SUMMARY", {})))
    return out


def flatten(out):
    for s in STUDIES:
        muts = json.loads((out / f"{s}_mutations.json").read_text())
        rows = []
        for v in muts:
            if v.get("mutationType") in SKIP_TYPES:
                continue
            a, r = v.get("tumorAltCount"), v.get("tumorRefCount")
            vaf = a / (a + r) if a is not None and r is not None and a >= 0 and r >= 0 and a + r > 0 else ""
            rows.append([v["sampleId"], v["patientId"], v["gene"]["hugoGeneSymbol"], v.get("proteinChange", ""),
                         v.get("mutationType", ""), a if a is not None else "", r if r is not None else "", vaf,
                         v.get("chr", "")])
        with open(out / f"{s}_mutations.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["sample", "patient", "gene", "protein", "type", "alt", "ref", "vaf", "chr"])
            w.writerows(rows)

        tab = collections.defaultdict(dict)
        pat_of = {r[0]: r[1] for r in rows}
        for level in ("SAMPLE", "PATIENT"):
            d = json.loads((out / f"{s}_clinical_{level.lower()}.json").read_text())
            for x in d:
                if x["clinicalAttributeId"] not in ATTRS:
                    continue
                if level == "SAMPLE":
                    tab[x["sampleId"]][x["clinicalAttributeId"]] = x["value"]
                else:
                    for sm, pt in pat_of.items():
                        if pt == x["patientId"]:
                            tab[sm][x["clinicalAttributeId"]] = x["value"]
        cols = sorted({k for v in tab.values() for k in v})
        with open(out / f"{s}_clinical.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["sample"] + cols)
            for sm, v in sorted(tab.items()):
                w.writerow([sm] + [v.get(c, "") for c in cols])
        print(s, len(rows), "mutation rows,", len(tab), "samples with clinical data")


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    flatten(download(root, "--offline" in sys.argv))
