"""Flatten cBioPortal mutation and clinical JSON (data/public_vaf) into CSV tables."""
import csv, json, sys, pathlib
root = pathlib.Path(sys.argv[1]) / "data" / "public_vaf"
for s in ["mds_iwg_2022"]:
    muts = json.load(open(root / f"{s}_mutations.json"))
    with open(root / f"{s}_mutations.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["sample", "patient", "gene", "protein", "type", "alt", "ref", "vaf", "chr"])
        for m in muts:
            a, r = m.get("tumorAltCount"), m.get("tumorRefCount")
            v = a / (a + r) if a is not None and r is not None and a >= 0 and r >= 0 and a + r > 0 else ""
            w.writerow([m["sampleId"], m["patientId"], m["gene"]["hugoGeneSymbol"], m.get("proteinChange", ""),
                        m.get("mutationType", ""), a, r, v, m.get("chr", "")])
    for t in ["patient", "sample"]:
        rows = json.load(open(root / f"{s}_clinical_{t}.json")); key = "patientId" if t == "patient" else "sampleId"
        tab, cols = {}, set()
        for x in rows:
            tab.setdefault(x[key], {"patient": x["patientId"]})[x["clinicalAttributeId"]] = x["value"]; cols.add(x["clinicalAttributeId"])
        cols = sorted(cols)
        with open(root / f"{s}_clinical_{t}.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow([key] + ["patient"] + cols)
            for k, v in tab.items(): w.writerow([k, v["patient"]] + [v.get(c, "") for c in cols])
    print(s, "done")
