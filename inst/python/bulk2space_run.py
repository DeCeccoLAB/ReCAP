#!/usr/bin/env python3

import gc
import json
import traceback
import shutil
from pathlib import Path
import argparse
from bulk2space import Bulk2Space


# =========================
# CONFIG
# =========================
RATIO_NUM = 5
TOP_MARKER_NUM = 2000
GPU = 0
BATCH_SIZE = 512
LEARNING_RATE = 1e-4
HIDDEN_SIZE = 256
EPOCH_NUM = 20
SPOT_NUM = 500
CELL_NUM = 10
K = 10


# =========================
# CORE
# =========================
def run_bulk2space(
    bulk_file,
    sc_data,
    sc_meta,
    st_data,
    st_meta,
    out_dir,
    overwrite=False
):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    patient_id = Path(bulk_file).stem
    patient_dir = out_dir / patient_id

    # -------------------------
    # SAFE OVERWRITE CONTROL
    # -------------------------
    if patient_dir.exists():
        shutil.rmtree(patient_dir)

    patient_dir.mkdir(parents=True, exist_ok=True)

    print(f"\n[Bulk2Space] Processing {patient_id}", flush=True)

    model = Bulk2Space()

    # -------------------------
    # VAE GENERATION
    # -------------------------
    generate_sc_meta, generate_sc_data = model.train_vae_and_generate(
        input_bulk_path=bulk_file,
        input_sc_data_path=sc_data,
        input_sc_meta_path=sc_meta,
        input_st_data_path=st_data,
        input_st_meta_path=st_meta,
        ratio_num=RATIO_NUM,
        top_marker_num=TOP_MARKER_NUM,
        gpu=GPU,
        batch_size=BATCH_SIZE,
        learning_rate=LEARNING_RATE,
        hidden_size=HIDDEN_SIZE,
        epoch_num=EPOCH_NUM,
        generate_save_dir=str(patient_dir),
        generate_save_name=f"{patient_id}_generated"
    )

    # -------------------------
    # SAVE GENERATED DATA
    # -------------------------
    gen_meta_path = patient_dir / f"{patient_id}_generate_sc_meta.csv"
    gen_data_path = patient_dir / f"{patient_id}_generate_sc_data.csv"

    generate_sc_meta.to_csv(gen_meta_path, index=False)
    generate_sc_data.to_csv(gen_data_path)

    # -------------------------
    # DECONVOLUTION
    # -------------------------
    df_meta, df_data = model.train_df_and_spatial_deconvolution(
        generate_sc_meta,
        generate_sc_data,
        input_st_data_path=st_data,
        input_st_meta_path=st_meta,
        spot_num=SPOT_NUM,
        cell_num=CELL_NUM,
        df_save_dir=str(patient_dir),
        df_save_name=f"{patient_id}_df",
        k=K
    )

    df_meta.to_csv(patient_dir / f"{patient_id}_df_meta.csv", index=False)
    df_data.to_csv(patient_dir / f"{patient_id}_df_data.csv")

    # -------------------------
    # CLEANUP
    # -------------------------
    del model
    gc.collect()

    # -------------------------
    # STATUS FILE (NO QC)
    # -------------------------
    status = {
        "patient_id": patient_id,
        "status": "OK",
        "paths": {
            "df_meta": str(patient_dir / f"{patient_id}_df_meta.csv"),
            "df_data": str(patient_dir / f"{patient_id}_df_data.csv"),
            "gen_meta": str(gen_meta_path),
            "gen_data": str(gen_data_path)
        }
    }

    with open(patient_dir / "status.json", "w") as f:
        json.dump(status, f, indent=2)

    print(f"[Bulk2Space] DONE {patient_id}", flush=True)

    return patient_id


# =========================
# MAIN
# =========================
def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--bulk", required=True)
    parser.add_argument("--sc-data", required=True)
    parser.add_argument("--sc-meta", required=True)
    parser.add_argument("--st-data", required=True)
    parser.add_argument("--st-meta", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--overwrite", action="store_true")

    args = parser.parse_args()

    bulk_path = Path(args.bulk)
    out_dir = Path(args.out_dir)

    out_dir.mkdir(parents=True, exist_ok=True)

    bulk_files = sorted(bulk_path.glob("*.csv"))

    report = []

    for bf in bulk_files:

        patient_id = bf.stem

        try:
            run_bulk2space(
                bulk_file=str(bf),
                sc_data=args.sc_data,
                sc_meta=args.sc_meta,
                st_data=args.st_data,
                st_meta=args.st_meta,
                out_dir=out_dir,
                overwrite=args.overwrite
            )

            report.append({
                "patient_id": patient_id,
                "status": "OK"
            })

        except Exception:
            report.append({
                "patient_id": patient_id,
                "status": "FAILED",
                "error": traceback.format_exc()
            })

    with open(out_dir / "bulk2space_report.json", "w") as f:
        json.dump(report, f, indent=2)


if __name__ == "__main__":
    main()
