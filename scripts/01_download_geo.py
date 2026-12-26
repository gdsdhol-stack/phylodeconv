"""Download strictly healthy/control PBMC scRNA-seq count matrices from NCBI GEO.

All 38 biological donors across 7 vertebrate species and 11 GEO series are verified
healthy, SPF, mock/day-0, or pair-fed thermoneutral control samples.
"""

from __future__ import annotations

import os
import sys
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple


def _gsm_url(gsm: str, filename: str) -> str:
    prefix = gsm[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{filename}"


def _gse_url(gse: str, filename: str) -> str:
    prefix = gse[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/{filename}"


# Exact curated healthy/control downloads grouped by species
DOWNLOADS: Dict[str, List[Tuple[str, str]]] = {
    "cattle": [
        ("GSE166245_GSM5066754_CO_barcodes.tsv.gz", _gsm_url("GSM5066754", "GSM5066754_CO_barcodes.tsv.gz")),
        ("GSE166245_GSM5066754_CO_features.tsv.gz", _gsm_url("GSM5066754", "GSM5066754_CO_features.tsv.gz")),
        ("GSE166245_GSM5066754_CO_matrix.mtx.gz", _gsm_url("GSM5066754", "GSM5066754_CO_matrix.mtx.gz")),
        ("GSE338587_PFTN0205_filter_feature.h5ad", _gse_url("GSE338587", "GSE338587_PFTN0205_filter_feature.h5ad")),
        ("GSE338587_PFTN0305_filter_feature.h5ad", _gse_url("GSE338587", "GSE338587_PFTN0305_filter_feature.h5ad")),
        ("GSE338587_PFTN0350_filter_feature.h5ad", _gse_url("GSE338587", "GSE338587_PFTN0350_filter_feature.h5ad")),
    ],
    "swine": [
        ("GSE164263_GSM5005383_TBS_ctrl_5_barcodes.tsv.gz", _gsm_url("GSM5005383", "GSM5005383_TBS_ctrl_5_barcodes.tsv.gz")),
        ("GSE164263_GSM5005383_TBS_ctrl_5_features.tsv.gz", _gsm_url("GSM5005383", "GSM5005383_TBS_ctrl_5_features.tsv.gz")),
        ("GSE164263_GSM5005383_TBS_ctrl_5_matrix.mtx.gz", _gsm_url("GSM5005383", "GSM5005383_TBS_ctrl_5_matrix.mtx.gz")),
        ("GSE164263_GSM5005384_TBS_ctrl_24_barcodes.tsv.gz", _gsm_url("GSM5005384", "GSM5005384_TBS_ctrl_24_barcodes.tsv.gz")),
        ("GSE164263_GSM5005384_TBS_ctrl_24_features.tsv.gz", _gsm_url("GSM5005384", "GSM5005384_TBS_ctrl_24_features.tsv.gz")),
        ("GSE164263_GSM5005384_TBS_ctrl_24_matrix.mtx.gz", _gsm_url("GSM5005384", "GSM5005384_TBS_ctrl_24_matrix.mtx.gz")),
        ("GSE220297_GSM6797942_pigpbmc1_barcodes.tsv.gz", _gsm_url("GSM6797942", "GSM6797942_pigpbmc1barcodes.tsv.gz")),
        ("GSE220297_GSM6797942_pigpbmc1_features.tsv.gz", _gsm_url("GSM6797942", "GSM6797942_pigpbmc1features.tsv.gz")),
        ("GSE220297_GSM6797942_pigpbmc1_matrix.mtx.gz", _gsm_url("GSM6797942", "GSM6797942_pigpbmc1matrix.mtx.gz")),
        ("GSE220297_GSM6797943_pigpbmc2_barcodes.tsv.gz", _gsm_url("GSM6797943", "GSM6797943_pigpbmc2barcodes.tsv.gz")),
        ("GSE220297_GSM6797943_pigpbmc2_features.tsv.gz", _gsm_url("GSM6797943", "GSM6797943_pigpbmc2features.tsv.gz")),
        ("GSE220297_GSM6797943_pigpbmc2_matrix.mtx.gz", _gsm_url("GSM6797943", "GSM6797943_pigpbmc2matrix.mtx.gz")),
    ],
    "mouse": [
        ("GSE343642_GSM9959047_Control_Rep1_barcodes.tsv.gz", _gsm_url("GSM9959047", "GSM9959047_scPB_Control_Rep1_barcodes.tsv.gz")),
        ("GSE343642_GSM9959047_Control_Rep1_features.tsv.gz", _gsm_url("GSM9959047", "GSM9959047_scPB_Control_Rep1_features.tsv.gz")),
        ("GSE343642_GSM9959047_Control_Rep1_matrix.mtx.gz", _gsm_url("GSM9959047", "GSM9959047_scPB_Control_Rep1_matrix.mtx.gz")),
        ("GSE343642_GSM9959048_Control_Rep2_barcodes.tsv.gz", _gsm_url("GSM9959048", "GSM9959048_scPB_Control_Rep2_barcodes.tsv.gz")),
        ("GSE343642_GSM9959048_Control_Rep2_features.tsv.gz", _gsm_url("GSM9959048", "GSM9959048_scPB_Control_Rep2_features.tsv.gz")),
        ("GSE343642_GSM9959048_Control_Rep2_matrix.mtx.gz", _gsm_url("GSM9959048", "GSM9959048_scPB_Control_Rep2_matrix.mtx.gz")),
        ("GSE353538_GSM10178093_SPFC2_barcodes.tsv.gz", _gsm_url("GSM10178093", "GSM10178093_SPFC2_barcodes.tsv.gz")),
        ("GSE353538_GSM10178093_SPFC2_features.tsv.gz", _gsm_url("GSM10178093", "GSM10178093_SPFC2_features.tsv.gz")),
        ("GSE353538_GSM10178093_SPFC2_matrix.mtx.gz", _gsm_url("GSM10178093", "GSM10178093_SPFC2_matrix.mtx.gz")),
        ("GSE353538_GSM10178094_SPFC3_barcodes.tsv.gz", _gsm_url("GSM10178094", "GSM10178094_SPFC3_barcodes.tsv.gz")),
        ("GSE353538_GSM10178094_SPFC3_features.tsv.gz", _gsm_url("GSM10178094", "GSM10178094_SPFC3_features.tsv.gz")),
        ("GSE353538_GSM10178094_SPFC3_matrix.mtx.gz", _gsm_url("GSM10178094", "GSM10178094_SPFC3_matrix.mtx.gz")),
        ("GSE353538_GSM10178095_SPFC4_barcodes.tsv.gz", _gsm_url("GSM10178095", "GSM10178095_SPFC4_barcodes.tsv.gz")),
        ("GSE353538_GSM10178095_SPFC4_features.tsv.gz", _gsm_url("GSM10178095", "GSM10178095_SPFC4_features.tsv.gz")),
        ("GSE353538_GSM10178095_SPFC4_matrix.mtx.gz", _gsm_url("GSM10178095", "GSM10178095_SPFC4_matrix.mtx.gz")),
    ],
    "human": [
        ("GSE135779_genes.tsv.gz", _gse_url("GSE135779", "GSE135779_genes.tsv.gz")),
        ("GSE135779_GSM4029940_aHD1_barcodes.tsv.gz", _gsm_url("GSM4029940", "GSM4029940_JB19001_barcodes.tsv.gz")),
        ("GSE135779_GSM4029940_aHD1_matrix.mtx.gz", _gsm_url("GSM4029940", "GSM4029940_JB19001_matrix.mtx.gz")),
        ("GSE135779_GSM4029942_aHD3_barcodes.tsv.gz", _gsm_url("GSM4029942", "GSM4029942_JB19003_barcodes.tsv.gz")),
        ("GSE135779_GSM4029942_aHD3_matrix.mtx.gz", _gsm_url("GSM4029942", "GSM4029942_JB19003_matrix.mtx.gz")),
        ("GSE135779_GSM4029947_aHD4_barcodes.tsv.gz", _gsm_url("GSM4029947", "GSM4029947_JB19009_barcodes.tsv.gz")),
        ("GSE135779_GSM4029947_aHD4_matrix.mtx.gz", _gsm_url("GSM4029947", "GSM4029947_JB19009_matrix.mtx.gz")),
        ("GSE135779_GSM4029948_aHD5_barcodes.tsv.gz", _gsm_url("GSM4029948", "GSM4029948_JB19010_barcodes.tsv.gz")),
        ("GSE135779_GSM4029948_aHD5_matrix.mtx.gz", _gsm_url("GSM4029948", "GSM4029948_JB19010_matrix.mtx.gz")),
        ("GSE135779_GSM4029949_aHD6_barcodes.tsv.gz", _gsm_url("GSM4029949", "GSM4029949_JB19011_barcodes.tsv.gz")),
        ("GSE135779_GSM4029949_aHD6_matrix.mtx.gz", _gsm_url("GSM4029949", "GSM4029949_JB19011_matrix.mtx.gz")),
        ("GSE220297_GSM6797944_hpbmc1_barcodes.tsv.gz", _gsm_url("GSM6797944", "GSM6797944_hpbmc1barcodes.tsv.gz")),
        ("GSE220297_GSM6797944_hpbmc1_features.tsv.gz", _gsm_url("GSM6797944", "GSM6797944_hpbmc1features.tsv.gz")),
        ("GSE220297_GSM6797944_hpbmc1_matrix.mtx.gz", _gsm_url("GSM6797944", "GSM6797944_hpbmc1matrix.mtx.gz")),
        ("GSE220297_GSM6797945_hpbmc2_barcodes.tsv.gz", _gsm_url("GSM6797945", "GSM6797945_hpbmc2barcodes.tsv.gz")),
        ("GSE220297_GSM6797945_hpbmc2_features.tsv.gz", _gsm_url("GSM6797945", "GSM6797945_hpbmc2features.tsv.gz")),
        ("GSE220297_GSM6797945_hpbmc2_matrix.mtx.gz", _gsm_url("GSM6797945", "GSM6797945_hpbmc2matrix.mtx.gz")),
    ],
    "horse": [
        ("GSE148416_GSM4468651_s1.txt.gz", _gsm_url("GSM4468651", "GSM4468651_s1_pbmc_10x_esat.txt.gz")),
        ("GSE148416_GSM4468652_s2.txt.gz", _gsm_url("GSM4468652", "GSM4468652_s2_pbmc_10x_esat.txt.gz")),
        ("GSE148416_GSM4468653_s3.txt.gz", _gsm_url("GSM4468653", "GSM4468653_s3_pbmc_10x_esat.txt.gz")),
        ("GSE148416_GSM4468654_s4.txt.gz", _gsm_url("GSM4468654", "GSM4468654_s4_pbmc_10x_esat.txt.gz")),
        ("GSE148416_GSM4468655_s5.txt.gz", _gsm_url("GSM4468655", "GSM4468655_s5_pbmc_10x_esat.txt.gz")),
        ("GSE148416_GSM4468656_s6.txt.gz", _gsm_url("GSM4468656", "GSM4468656_s6_pbmc_10x_esat.txt.gz")),
        ("GSE148416_GSM4468657_s7.txt.gz", _gsm_url("GSM4468657", "GSM4468657_s7_pbmc_10x_esat.txt.gz")),
    ],
    "dog": [
        ("GSE301630_GSM9086671_Healthy1_barcodes.tsv.gz", _gsm_url("GSM9086671", "GSM9086671_Healthy1_barcodes.tsv.gz")),
        ("GSE301630_GSM9086671_Healthy1_features.tsv.gz", _gsm_url("GSM9086671", "GSM9086671_Healthy1_features.tsv.gz")),
        ("GSE301630_GSM9086671_Healthy1_matrix.mtx.gz", _gsm_url("GSM9086671", "GSM9086671_Healthy1_matrix.mtx.gz")),
        ("GSE301630_GSM9086672_Healthy2_barcodes.tsv.gz", _gsm_url("GSM9086672", "GSM9086672_Healthy2_barcodes.tsv.gz")),
        ("GSE301630_GSM9086672_Healthy2_features.tsv.gz", _gsm_url("GSM9086672", "GSM9086672_Healthy2_features.tsv.gz")),
        ("GSE301630_GSM9086672_Healthy2_matrix.mtx.gz", _gsm_url("GSM9086672", "GSM9086672_Healthy2_matrix.mtx.gz")),
        ("GSE301630_GSM9086673_Healthy3_barcodes.tsv.gz", _gsm_url("GSM9086673", "GSM9086673_Healthy3_barcodes.tsv.gz")),
        ("GSE301630_GSM9086673_Healthy3_features.tsv.gz", _gsm_url("GSM9086673", "GSM9086673_Healthy3_features.tsv.gz")),
        ("GSE301630_GSM9086673_Healthy3_matrix.mtx.gz", _gsm_url("GSM9086673", "GSM9086673_Healthy3_matrix.mtx.gz")),
        ("GSE301630_GSM9086674_Healthy4_barcodes.tsv.gz", _gsm_url("GSM9086674", "GSM9086674_Healthy4_barcodes.tsv.gz")),
        ("GSE301630_GSM9086674_Healthy4_features.tsv.gz", _gsm_url("GSM9086674", "GSM9086674_Healthy4_features.tsv.gz")),
        ("GSE301630_GSM9086674_Healthy4_matrix.mtx.gz", _gsm_url("GSM9086674", "GSM9086674_Healthy4_matrix.mtx.gz")),
        ("GSE301630_GSM9086675_Healthy5_barcodes.tsv.gz", _gsm_url("GSM9086675", "GSM9086675_Healthy5_barcodes.tsv.gz")),
        ("GSE301630_GSM9086675_Healthy5_features.tsv.gz", _gsm_url("GSM9086675", "GSM9086675_Healthy5_features.tsv.gz")),
        ("GSE301630_GSM9086675_Healthy5_matrix.mtx.gz", _gsm_url("GSM9086675", "GSM9086675_Healthy5_matrix.mtx.gz")),
        ("GSE301630_GSM9086676_Healthy6_barcodes.tsv.gz", _gsm_url("GSM9086676", "GSM9086676_Healthy6_barcodes.tsv.gz")),
        ("GSE301630_GSM9086676_Healthy6_features.tsv.gz", _gsm_url("GSM9086676", "GSM9086676_Healthy6_features.tsv.gz")),
        ("GSE301630_GSM9086676_Healthy6_matrix.mtx.gz", _gsm_url("GSM9086676", "GSM9086676_Healthy6_matrix.mtx.gz")),
    ],
    "chicken": [
        # Strictly unstimulated baseline: GSE220071 Mock (day 0) + GSE224329 (4 healthy Bovans Robust PBMC reps)
        ("GSE220071_GSM6784607_Mock_barcodes.tsv.gz", _gsm_url("GSM6784607", "GSM6784607_barcodes.tsv.gz")),
        ("GSE220071_GSM6784607_Mock_genes.tsv.gz", _gsm_url("GSM6784607", "GSM6784607_genes.tsv.gz")),
        ("GSE220071_GSM6784607_Mock_matrix.mtx.gz", _gsm_url("GSM6784607", "GSM6784607_A_matrix.mtx.gz")),
        ("GSE224329_final_barcodes.tsv.gz", _gse_url("GSE224329", "GSE224329_final_barcodes.tsv.gz")),
        ("GSE224329_final_feats.tsv.gz", _gse_url("GSE224329", "GSE224329_final_feats.tsv.gz")),
        ("GSE224329_final_matrix.mtx.gz", _gse_url("GSE224329", "GSE224329_final_matrix.mtx.gz")),
    ],
}


def download_all(out_root: Path) -> None:
    for sp, items in DOWNLOADS.items():
        sp_dir = out_root / sp
        sp_dir.mkdir(parents=True, exist_ok=True)
        print(f"=== {sp} ({len(items)} files) ===", flush=True)
        for fname, url in items:
            dest = sp_dir / fname
            if dest.exists() and dest.stat().st_size > 1000:
                print(f"  [skip] {fname} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
                continue
            tmp = dest.with_suffix(dest.suffix + ".part")
            urllib.request.urlretrieve(url, tmp)
            os.replace(tmp, dest)
            print(f"  [ok]   {fname} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("raw_geo")
    download_all(root)
