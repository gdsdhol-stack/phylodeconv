"""Build factual per-donor GEO metadata CSV (donor_metadata.csv) from fetched GSM metadata and QC/annotated AnnData counts."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List

import anndata as ad
import pandas as pd


def _parse_chars(chars: List[str]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for item in chars:
        if ":" in item:
            k, v = item.split(":", 1)
            out[k.strip().lower()] = v.strip()
    return out


def _pick(d: Dict[str, str], keys: List[str], default: str = "not_reported") -> str:
    for k in keys:
        if k in d and d[k]:
            return d[k]
    return default


def main() -> int:
    scr = Path(sys.argv[1])
    out_csv = Path(sys.argv[2])
    raw_meta = json.loads((scr / "raw_gsm_metadata.json").read_text(encoding="utf-8"))
    qc_summary = json.loads((scr / "qc" / "qc_summary.json").read_text(encoding="utf-8"))

    # Exact donor -> (species, gse, gsm, platform, condition_override, notes)
    included_specs = [
        ("cattle", "cattle_GSM5066754_CO", "GSE166245", "GSM5066754", "10x_v3", "healthy_control", "Sole 10x bovine donor contributing Granulocyte (n=155)."),
        ("cattle", "cattle_PFTN0205", "GSE338587", "GSM9877861", "DNBelab_C4", "pair_fed_thermoneutral_control", "DNBelab C4 lacks neutrophils."),
        ("cattle", "cattle_PFTN0305", "GSE338587", "GSM9877863", "DNBelab_C4", "pair_fed_thermoneutral_control", "DNBelab C4 lacks neutrophils."),
        ("cattle", "cattle_PFTN0350", "GSE338587", "GSM9877859", "DNBelab_C4", "pair_fed_thermoneutral_control", "DNBelab C4 lacks neutrophils."),
        ("swine", "swine_GSM5005383", "GSE164263", "GSM5005383", "10x_v3", "pbs_tbs_control", "Gottingen minipig TBS-injected control."),
        ("swine", "swine_GSM5005384", "GSE164263", "GSM5005384", "10x_v3", "pbs_tbs_control", "Gottingen minipig TBS-injected control."),
        ("swine", "swine_GSM6797942", "GSE220297", "GSM6797942", "10x_v3", "healthy", "6-month healthy pig PBMC."),
        ("swine", "swine_GSM6797943", "GSE220297", "GSM6797943", "10x_v3", "healthy", "6-month healthy pig PBMC."),
        ("mouse", "mouse_GSM9959047", "GSE343642", "GSM9959047", "10x_v3", "control", "Peripheral blood immune cells control replicate 1."),
        ("mouse", "mouse_GSM9959048", "GSE343642", "GSM9959048", "10x_v3", "control", "Peripheral blood immune cells control replicate 2."),
        ("mouse", "mouse_GSM10178093", "GSE353538", "GSM10178093", "10x_v3", "spf_healthy", "SPF mouse peripheral blood."),
        ("mouse", "mouse_GSM10178094", "GSE353538", "GSM10178094", "10x_v3", "spf_healthy", "SPF mouse peripheral blood."),
        ("mouse", "mouse_GSM10178095", "GSE353538", "GSM10178095", "10x_v3", "spf_healthy", "SPF mouse peripheral blood."),
        ("human", "human_GSM4029940_aHD1", "GSE135779", "GSM4029940", "10x_v2", "healthy_adult_control", "Adult healthy donor control from SLE study."),
        ("human", "human_GSM4029942_aHD3", "GSE135779", "GSM4029942", "10x_v2", "healthy_adult_control", "Adult healthy donor control from SLE study."),
        ("human", "human_GSM4029947_aHD4", "GSE135779", "GSM4029947", "10x_v2", "healthy_adult_control", "Adult healthy donor control from SLE study."),
        ("human", "human_GSM4029948_aHD5", "GSE135779", "GSM4029948", "10x_v2", "healthy_adult_control", "Adult healthy donor control from SLE study."),
        ("human", "human_GSM4029949_aHD6", "GSE135779", "GSM4029949", "10x_v2", "healthy_adult_control", "Adult healthy donor control from SLE study."),
        ("human", "human_GSM6797944_hpbmc1", "GSE220297", "GSM6797944", "10x_v3", "healthy_adult", "25y healthy human PBMC."),
        ("human", "human_GSM6797945_hpbmc2", "GSE220297", "GSM6797945", "10x_v3", "healthy_adult", "25y healthy human PBMC."),
        ("horse", "horse_GSM4468651_BEN", "GSE148416", "GSM4468651", "10x_v2_ESAT", "healthy", "Single equine GEO series; ESAT counts."),
        ("horse", "horse_GSM4468652_BOUNCE", "GSE148416", "GSM4468652", "10x_v2_ESAT", "healthy", "Single equine GEO series; ESAT counts."),
        ("horse", "horse_GSM4468653_IDO", "GSE148416", "GSM4468653", "10x_v2_ESAT", "healthy", "Single equine GEO series; ESAT counts."),
        ("horse", "horse_GSM4468654_JJ", "GSE148416", "GSM4468654", "10x_v2_ESAT", "healthy", "Single equine GEO series; ESAT counts."),
        ("horse", "horse_GSM4468655_MEMPHIS", "GSE148416", "GSM4468655", "10x_v2_ESAT", "healthy", "Single equine GEO series; ESAT counts."),
        ("horse", "horse_GSM4468656_ROANIE", "GSE148416", "GSM4468656", "10x_v2_ESAT", "healthy", "Single equine GEO series; ESAT counts."),
        ("horse", "horse_GSM4468657_STARDUST", "GSE148416", "GSM4468657", "10x_v2_ESAT", "healthy", "Single equine GEO series; ESAT counts."),
        ("dog", "dog_GSM9086671_H1", "GSE301630", "GSM9086671", "10x_v2_or_v3", "healthy", "Canine CD4+ neutrophils verified."),
        ("dog", "dog_GSM9086672_H2", "GSE301630", "GSM9086672", "10x_v2_or_v3", "healthy", "Canine CD4+ neutrophils verified."),
        ("dog", "dog_GSM9086673_H3", "GSE301630", "GSM9086673", "10x_v2_or_v3", "healthy", "Canine CD4+ neutrophils verified."),
        ("dog", "dog_GSM9086674_H4", "GSE301630", "GSM9086674", "10x_v2_or_v3", "healthy", "Canine CD4+ neutrophils verified."),
        ("dog", "dog_GSM9086675_H5", "GSE301630", "GSM9086675", "10x_v2_or_v3", "healthy", "Canine CD4+ neutrophils verified."),
        ("dog", "dog_GSM9086676_H6", "GSE301630", "GSM9086676", "10x_v2_or_v3", "healthy", "Canine CD4+ neutrophils verified."),
        ("dog", "dog_GSM9368228_HC", "GSE313451", "GSM9368228", "10x_cf6", "non_leishmania_control", "Second independent canine study (pb_r=0.9447 vs GSE301630); CD4+ neutrophils verified."),
        ("dog", "dog_GSM9368229_H3", "GSE313451", "GSM9368229", "10x_cf6", "non_leishmania_control", "Second independent canine study (pb_r=0.9447 vs GSE301630); CD4+ neutrophils verified."),
        ("chicken", "chicken_GSM6784607_Mock", "GSE220071", "GSM6784607", "10x_v3", "unstimulated_mock_day0", "SPF male day-0 Mock; elevated basal ISGs mitigated via exclude_isgs=True."),
        ("chicken", "chicken_GSE224329_S1", "GSE224329", "GSM7019503", "10x_v3", "healthy_unstimulated", "Bovans Robust biological replicate 1."),
        ("chicken", "chicken_GSE224329_S2", "GSE224329", "GSM7019504", "10x_v3", "healthy_unstimulated", "Bovans Robust biological replicate 2."),
        ("chicken", "chicken_GSE224329_S3", "GSE224329", "GSM7019505", "10x_v3", "healthy_unstimulated", "Bovans Robust biological replicate 3."),
    ]

    # Lookup QC and annotated counts per donor
    qc_map: Dict[str, Dict[str, object]] = {}
    for sp, entry in qc_summary.items():
        for rec in entry["qc_records"]:
            qc_map[rec["donor"]] = rec

    ann_counts: Dict[str, int] = {}
    for sp in ("cattle", "swine", "mouse", "human", "horse", "dog", "chicken"):
        a = ad.read_h5ad(scr / "h5ad" / f"{sp}_annotated.h5ad", backed="r")
        vc = a.obs["donor"].value_counts()
        for d, c in vc.items():
            ann_counts[str(d)] = int(c)
        a.file.close()

    rows = []
    for sp, donor, gse, gsm, plat, cond, note in included_specs:
        rec = raw_meta.get(gse, {}).get(gsm, {})
        ch = _parse_chars(rec.get("chars", []))
        qr = qc_map.get(donor, {})
        rows.append({
            "species": sp,
            "donor_id": donor,
            "geo_series": gse,
            "geo_sample": gsm,
            "status": "included",
            "condition": cond,
            "sex": _pick(ch, ["sex"]),
            "age": _pick(ch, ["age", "age (yo)"]),
            "breed_or_strain": _pick(ch, ["breed", "strain", "genotype"]),
            "tissue": _pick(ch, ["tissue"], rec.get("source", "PBMC") or "PBMC"),
            "platform": plat,
            "raw_cells": int(qr.get("raw_cells", 0)),
            "post_qc_cells": int(qr.get("post_qc_cells", 0)),
            "annotated_immune_cells": int(ann_counts.get(donor, 0)),
            "notes": note,
        })

    excluded_specs = [
        ("chicken", "chicken_GSE224329_S4", "GSE224329", "GSM7019506", "10x_v3", "healthy_unstimulated", "Excluded: technical duplicate of S3 (4,890/4,893 shared 10x barcodes, pseudobulk r=0.999991)."),
        ("chicken", "chicken_GSM6862096_In4", "GSE220071", "GSM6862096", "10x_v3", "4d_post_inactivated_IBV_vaccine", "Excluded: post-vaccination stimulated state (present in v0.3.0, dropped in v0.4.0)."),
        ("chicken", "chicken_GSM6862097_Live4", "GSE220071", "GSM6862097", "10x_v3", "4d_post_live_IBV_vaccine", "Excluded: post-vaccination stimulated state (present in v0.3.0, dropped in v0.4.0)."),
        ("cattle", "cattle_GSE225962_C", "GSE225962", "GSM7061075", "10x_v3", "no_LPS_control", "Excluded: exact duplicate matrix of GSE166245 GSM5066754_CO (bc_ov=1.0000, pb_r=1.00000)."),
        ("cattle", "cattle_GSE218065_ctrl", "GSE218065", "GSM6734048", "10x_v3_raw", "control", "Excluded: 1,154 cells, lacks neutrophils (0% CSF3R/CXCR2), strong batch separation."),
        ("horse", "horse_GSE167260_s1", "GSE167260", "GSM5100473", "10x_v2_ESAT", "pre_infection_reanalysis", "Excluded: GEO explicitly labels as reanalysis of GSE148416 s1 (not an independent donor)."),
    ]
    for i, gsm in enumerate(["GSM7050908", "GSM7050909", "GSM7050910", "GSM7050911", "GSM7050912", "GSM7050913", "GSM7050914"], 1):
        excluded_specs.append((
            "dog", f"dog_GSE225599_H{i}", "GSE225599", gsm, "10x_v3_CanFam3.1", "healthy",
            "Excluded: CanFam3.1 annotation artifact (CD79A=6,652 vs 296/123 CPM across 100% of T cells; MYO7A/RTL5/RPL32 100x-5000x inflated).",
        ))

    for sp, donor, gse, gsm, plat, cond, note in excluded_specs:
        rec = raw_meta.get(gse, {}).get(gsm, {})
        ch = _parse_chars(rec.get("chars", []))
        rows.append({
            "species": sp,
            "donor_id": donor,
            "geo_series": gse,
            "geo_sample": gsm,
            "status": "excluded",
            "condition": cond,
            "sex": _pick(ch, ["sex"]),
            "age": _pick(ch, ["age", "age (yo)"]),
            "breed_or_strain": _pick(ch, ["breed", "strain", "genotype"]),
            "tissue": _pick(ch, ["tissue"], rec.get("source", "PBMC") or "PBMC"),
            "platform": plat,
            "raw_cells": 0,
            "post_qc_cells": 0,
            "annotated_immune_cells": 0,
            "notes": note,
        })

    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    inc = df[df["status"] == "included"]
    exc = df[df["status"] == "excluded"]
    print(f"Wrote {out_csv}: {len(inc)} included donors ({inc['geo_series'].nunique()} GEO series, {inc['annotated_immune_cells'].sum()} immune cells), {len(exc)} excluded samples documented.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
