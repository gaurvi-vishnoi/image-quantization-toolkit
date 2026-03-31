# plot_analysis_results.py

import sys, csv, os
from collections import defaultdict
import matplotlib.pyplot as plt
import math

if len(sys.argv) < 3:
    print("Usage: python plot_analysis_results.py analysis_results.csv out_prefix")
    sys.exit(1)

csv_path = sys.argv[1]
out_prefix = sys.argv[2].rstrip("/\\")    # e.g. "plots/plot"

# data structures:
# mse_data[image][M][Q] = mse
# mae_data[image][M][Q] = mae
mse_data = defaultdict(lambda: defaultdict(dict))
mae_data = defaultdict(lambda: defaultdict(dict))
Qs_by = defaultdict(set)
Ms_by = defaultdict(set)

with open(csv_path, newline='') as f:
    rdr = csv.DictReader(f)
    for row in rdr:
        image = row.get('image')
        if image is None:
            continue
        try:
            Q = int(row['Q'])
            M = int(row['M'])
        except Exception:
            continue
        # parse numbers safely
        try:
            mse = float(row.get('MSE_total', 'nan'))
        except:
            mse = math.nan
        try:
            mae = float(row.get('MAE_total', 'nan'))
        except:
            mae = math.nan

        if math.isfinite(mse):
            mse_data[image][M][Q] = mse
        if math.isfinite(mae):
            mae_data[image][M][Q] = mae

        Qs_by[image].add(Q)
        Ms_by[image].add(M)

# ensure output folder exists (if out_prefix contains path)
out_dir = os.path.dirname(out_prefix)
if out_dir:
    os.makedirs(out_dir, exist_ok=True)

for image in sorted(set(list(mse_data.keys()) + list(mae_data.keys()))):
    Qs = sorted(Qs_by[image]) if image in Qs_by else []
    Ms = sorted(Ms_by[image]) if image in Ms_by else []

    if not Qs or not Ms:
        # nothing to plot for this image
        continue

    # --- MSE plot ---
    plt.figure(figsize=(8,5))
    for M in Ms:
        ys = [mse_data[image][M].get(q, None) for q in Qs]
        # filter out Nones for plotting
        x_plot = [q for q, v in zip(Qs, ys) if v is not None]
        y_plot = [v for v in ys if v is not None]
        if x_plot:
            plt.plot(x_plot, y_plot, marker='o', label=f"M={M}")
    plt.xlabel("Q (total bits)")
    plt.ylabel("MSE_total (sum over pixels & channels)")
    plt.title(f"{image} - MSE vs Q")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    fname_mse = f"{out_prefix}_{image}_MSE.png"
    plt.savefig(fname_mse)
    plt.close()
    print("Wrote", fname_mse)

    # --- MAE plot ---
    plt.figure(figsize=(8,5))
    for M in Ms:
        ys = [mae_data[image][M].get(q, None) for q in Qs]
        x_plot = [q for q, v in zip(Qs, ys) if v is not None]
        y_plot = [v for v in ys if v is not None]
        if x_plot:
            plt.plot(x_plot, y_plot, marker='o', label=f"M={M}")
    plt.xlabel("Q (total bits)")
    plt.ylabel("MAE_total (sum over pixels & channels)")
    plt.title(f"{image} - MAE vs Q")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    fname_mae = f"{out_prefix}_{image}_MAE.png"
    plt.savefig(fname_mae)
    plt.close()
    print("Wrote", fname_mae)

print("Done.")
