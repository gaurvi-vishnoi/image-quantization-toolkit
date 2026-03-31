# plot_extra_credit.py

import os, csv
import matplotlib.pyplot as plt
from collections import defaultdict
import math
import sys

csv_path = "extra_credit_analysis.csv"
out_dir = "plots"
os.makedirs(out_dir, exist_ok=True)

# data[img][M][mode][Q] = (mse, mae)
data = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
Qs_by = defaultdict(set)
Ms_by = defaultdict(set)

if not os.path.exists(csv_path):
    print("ERROR: cannot find", csv_path)
    sys.exit(1)

with open(csv_path, newline='') as f:
    rdr = csv.DictReader(f)
    missing = 0
    total = 0
    for r in rdr:
        total += 1
        img = r.get('image')
        if img is None or img.strip() == "":
            missing += 1
            continue
        try:
            Q = int(r.get('Q', '').strip())
        except:
            missing += 1
            continue
        try:
            M = int(r.get('M', '').strip())
        except:
            missing += 1
            continue
        mode = (r.get('mode') or "").strip()
        # parse MSE and MAE (be liberal with formats)
        def parse_float_field(d, key):
            v = d.get(key, "")
            try:
                return float(v)
            except:
                # try to strip and replace common thousands separators
                try:
                    return float(v.replace(",", ""))
                except:
                    return math.nan
        mse = parse_float_field(r, 'MSE_total')
        mae = parse_float_field(r, 'MAE_total')

        # if either missing, skip this row (we need both for plotting)
        if not (math.isfinite(mse) and math.isfinite(mae)):
            # still record Q and M, but skip storing numeric pair if desired
            # we will skip later when plotting if values missing
            # continue
            pass

        # store whatever we have (may be nan)
        data[img][M][mode][Q] = (mse, mae)
        Qs_by[img].add(Q)
        Ms_by[img].add(M)

print(f"Read CSV: total rows={total}, skipped rows={missing}")
print("Images found:", sorted(data.keys()))
for img in sorted(data.keys()):
    print(" ", img, "Ms:", sorted(Ms_by[img]), "Qs:", sorted(Qs_by[img]))

def safe_get(dct, q, idx):
    t = dct.get(q)
    return None if t is None else t[idx]

# If you want to force plotting for all three Ms even if CSV doesn't list them:
# preset_Ms = [-1, 128, 256]
# but here we'll use whatever Ms are present per image.

for img in sorted(data.keys()):
    Qs = sorted(Qs_by[img])
    Ms = sorted(Ms_by[img])
    if len(Ms) == 0:
        print("No M values for", img, " — skipping")
        continue
    if len(Qs) == 0:
        print("No Q values for", img, " — skipping")
        continue

    for M in Ms:
        # MSE plot
        plt.figure(figsize=(8,5))
        plotted_any = False
        for mode, style in [('equal','-o'), ('optimal','-s')]:
            x_plot = []
            y_plot = []
            for q in Qs:
                val = safe_get(data[img][M].get(mode, {}), q, 0)  # mse
                if val is None or not math.isfinite(val):
                    continue
                x_plot.append(q)
                y_plot.append(val)
            if x_plot:
                plt.plot(x_plot, y_plot, style, label=mode)
                plotted_any = True
        if plotted_any:
            plt.xlabel("Q (total bits)")
            plt.ylabel("MSE_total (sum over pixels & channels)")
            plt.title(f"{img} M={M} equal vs optimal (MSE)")
            plt.grid(True)
            plt.legend()
            plt.tight_layout()
            fname = os.path.join(out_dir, f"{img}_M{M}_MSE_equal_vs_optimal.png")
            plt.savefig(fname)
            plt.close()
            print("Wrote", fname)
        else:
            plt.close()
            print("No finite MSE points for", img, "M=", M, "- skipping MSE plot")

        # MAE plot
        plt.figure(figsize=(8,5))
        plotted_any = False
        for mode, style in [('equal','-o'), ('optimal','-s')]:
            x_plot = []
            y_plot = []
            for q in Qs:
                val = safe_get(data[img][M].get(mode, {}), q, 1)  # mae
                if val is None or not math.isfinite(val):
                    continue
                x_plot.append(q)
                y_plot.append(val)
            if x_plot:
                plt.plot(x_plot, y_plot, style, label=mode)
                plotted_any = True
        if plotted_any:
            plt.xlabel("Q (total bits)")
            plt.ylabel("MAE_total (sum over pixels & channels)")
            plt.title(f"{img} M={M} equal vs optimal (MAE)")
            plt.grid(True)
            plt.legend()
            plt.tight_layout()
            fname = os.path.join(out_dir, f"{img}_M{M}_MAE_equal_vs_optimal.png")
            plt.savefig(fname)
            plt.close()
            print("Wrote", fname)
        else:
            plt.close()
            print("No finite MAE points for", img, "M=", M, "- skipping MAE plot")

print("Done. Plots are in:", out_dir)
