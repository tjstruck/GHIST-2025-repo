from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
import os, glob, yaml, sys, pickle
import numpy as np, matplotlib.pyplot as plt

sys.path.insert(1, 'scripts')
from scoring_sweeps import ScoreSweeps
from scoring_yaml import relative_root_mean_squared_error
from table_dicts import *

table_dir = "results/latex_tables"
os.makedirs(table_dir, exist_ok=True)

# As in the paper's tables, rows after the top N_SHOWN are written commented out.
N_SHOWN = 3


def _dec(value):
    '''Decimal of a number as Python prints it, so rounding matches the printed value.'''
    return value if isinstance(value, Decimal) else Decimal(repr(float(value)))


def fmt_score(value):
    '''RRMSE, F1, recall and size: 4 decimals, trailing zeros dropped (e.g. 2.17, 1.0).'''
    return str(round(float(value), 4))


def fmt_param(key, value):
    '''
    Formats a demographic parameter as in the paper's tables (rounding half up):
    sizes and times as integers (e.g. 2026), migration rates in short scientific
    notation (e.g. 5.239e-4), and other values to 3 significant figures (e.g. 0.270).
    '''
    d = _dec(value)
    if 'size' in key or 'generations' in key:
        return str(int(d.quantize(Decimal(1), rounding=ROUND_HALF_UP)))
    if key == 'migration_rate':
        exp = d.adjusted()
        mant = d.scaleb(-exp).quantize(Decimal('0.001'), rounding=ROUND_HALF_UP)
        if mant >= 10:
            mant, exp = mant / 10, exp + 1
        return f"{mant.normalize()}e{exp}"
    return str(d.quantize(Decimal(1).scaleb(d.adjusted() - 2), rounding=ROUND_HALF_UP))


def write_table(chal, chal_method, header_cells, truth_cells, rows):
    '''
    Writes a challenge's results table as a full LaTeX table* like the paper's:
    header, Truth row, then ranked submissions as (cells, competitor, approach).
    '''
    caption, label = table_caption(chal)
    ncols = len(header_cells)
    lines = [
        "\\begin{table*}",
        "    \\centering",
        f"    \\begin{{tabular}}{{{'c' * ncols}ll}}",
        f"    {' & '.join(header_cells)} & Competitor & Approach\\\\",
        "    \\hline",
        f"    {' & '.join(truth_cells)} & Truth & \\\\",
    ]
    for i, (cells, name, approach) in enumerate(rows):
        comment = '' if i < N_SHOWN else '%'
        lines.append(f"    {comment}{' & '.join(cells)} & {name} & {approach} \\\\")
    lines += [
        "    \\hline",
        "    \\end{tabular}",
        f"    \\caption{{{caption}}}",
        f"    \\label{{{label}}}",
        "\\end{table*}",
    ]
    with open(f"{table_dir}/{chal}_res_table.latex", 'w') as fh:
        fh.write("\n".join(lines) + "\n")


res_dd = {}

# Final truth files only; the folder also holds the testing truth files.
for groundtruthfi in sorted(glob.glob("data/groundtruth/GHIST_2025_*_final_goldstandard*")):
    chal = Path(groundtruthfi).stem.split('GHIST_2025_')[-1].split('_final_goldstandard')[0]
    res_dd[chal] = {}
    if 'sweep' in chal:
        chal_method = 'sweep'
        keys = ['Recall', 'Size']
        sort_by, rev = "F1", True
        header_cells = ["F1", "Recall", "Size ($\\times$100 kb)"]
        n_sweeps = len([line for line in open(groundtruthfi) if line.strip()])
        truth_size = "$10^{-5}$" if n_sweeps == 1 else f"{n_sweeps}$\\times 10^{{-5}}$"
        truth_cells = ["1", "1", truth_size]
    else:
        chal_method = 'demographic'
        keys, col_dict = demo_dict(chal)
        sort_by, rev = "RRMSE", False
        with open(groundtruthfi) as stream:
            try:
                groundtruth = yaml.safe_load(stream)
            except yaml.YAMLError as exc:
                print(exc)
        header_cells = ["$RRMSE$"] + [col_dict[key] for key in keys]
        truth_cells = ["0"] + [fmt_param(key, groundtruth['parameters'][key]) for key in keys]

    for fname in glob.glob(f"data/final_submissions/{chal}/*"):
        stem = Path(fname).stem
        uid = stem.split("_")[-1]
        if uid.isdigit():
            continue
        res_dd[chal][uid] = {}

        if 'sweep' in chal:
            sweepscore = ScoreSweeps(fname, groundtruthfi)
            sweepscore.calculate_stats()
            res_dd[chal][uid]['Recall'] = sweepscore.true_positive_count / (sweepscore.true_positive_count + sweepscore.false_negative_count)
            res_dd[chal][uid]['Size'] = np.sum(sweepscore.interval_lengths) / 1e5
            res_dd[chal][uid]['F1'] = sweepscore.f1

        else:
            with open(fname) as stream:
                try:
                    submission = yaml.safe_load(stream)
                except yaml.YAMLError as exc:
                    print(exc)

            RRMSE = float(relative_root_mean_squared_error(np.array([groundtruth['parameters'][key] for key in keys]), np.array([submission['parameters'][key] for key in keys])))
            res_dd[chal][uid]['RRMSE'] = RRMSE
            for key in keys:
                res_dd[chal][uid][key] = float(submission['parameters'][key])

    # Best first. Sweep ties on F1 are broken by smaller predicted size, as in the paper.
    if chal_method == 'sweep':
        users_by_truthness = sorted(res_dd[chal], key=lambda u: (-res_dd[chal][u]['F1'], res_dd[chal][u]['Size']))
    else:
        users_by_truthness = sorted(res_dd[chal], key=lambda u: res_dd[chal][u][sort_by], reverse=rev)

    rows = []
    for uid in users_by_truthness:
        res = res_dd[chal][uid]
        if chal_method == 'sweep':
            cells = [fmt_score(res['F1']), fmt_score(res['Recall']), fmt_score(res['Size'])]
        else:
            cells = [fmt_score(res['RRMSE'])] + [fmt_param(key, res[key]) for key in keys]
        name, approach = table_entry(chal, uid)
        rows.append((cells, name, approach))
    # Admixture is still scored into results.bpkl, but the paper reports no table for it.
    if table_caption(chal) is not None:
        write_table(chal, chal_method, header_cells, truth_cells, rows)

pickle.dump(res_dd, open("results/results.bpkl", 'wb'))

# finals = glob.glob("data/final_submissions/*/*")

# participant = '.'.join(finals[0].split('/')[-1].split(f"{finals[0].split('/')[-2]}_")[-1].split('.')[:-1])

# # os.system('vcftools --gzvcf data/vcf/GHIST_2025_multisweep.15.final.vcf.gz --TajimaD 10000 --out results/out')
# # os.system('vcftools --gzvcf data/vcf/GHIST_2025_multisweep.15.final.vcf.gz --window-pi 10000 --out results/out')

# truth = [int(line.split()[1]) for line in open("data/groundtruth/GHIST_2025_multi_sweep_final_goldstandard.bed")]

# data = np.genfromtxt(fname="results/out.windowed.pi", delimiter="\t", skip_header=1)

# for fname in glob.glob("data/final_submissions/multi_sweep/*"):
#     stem = Path(fname).stem
#     uid = stem.split("_")[-1]
#     if uid.isdigit():
#         continue

#     fid = open(fname)
#     intervals = [(int(line.split()[1]), int(line.split()[2])) for line in fid if line.strip()]

#     fig = plt.figure(231412, figsize=(6, 2))
#     fig.clear()
#     ax = fig.add_subplot(111)

#     ax.plot(data[:,1]/1e6, data[:,3], '-', ms=2, color='C02', lw=0.5)
#     ax.set_ylabel("Nucleotide diversity", color='C02', fontsize=12)

#     for loc in truth:
#         ax.axvline(x=loc/1e6, color='k', lw=0.8, ls='--', alpha=0.7)

#     for left, right in intervals:
#         ax.axvspan(left/1e6, right/1e6, color='red', alpha=0.3)

#     ax.set_xlabel("Genomic position (Mb)")
#     #fig.text(0.5, 1.0, "Multiple Sweep Detection Challenge", va='top', ha='center', fontsize=15, color='blue')
#     fig.tight_layout(pad=0.1)
#     fig.subplots_adjust(top=0.89)
#     fig.savefig(f"results/submission_{uid}_multisweep.pdf")