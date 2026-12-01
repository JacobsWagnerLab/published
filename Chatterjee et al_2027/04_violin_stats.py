"""Step 4 - statistics and violin plots (experiment with CJW_Bb770).

Input : per_cell_fluorescence_bact_phase_omni_CURATED.csv from step 3
Output: statistics_CURATED.csv (pairwise Mann-Whitney vs PBS, Bonferroni, Cliff's delta),
        kruskal_wallis_CURATED.csv, violin_CURATED_bact_phase_omni_raw_Ylabel_STIX.{svg,pdf,_preview.png}

Statistics: Kruskal-Wallis across the four conditions, then two-sided Mann-Whitney U of each treatment vs PBS with
Bonferroni correction (x3). Cells are treated as independent observations. *** = adjusted p < 0.001.
Plot: Gaussian-KDE violins of per-cell mean raw intensity, one dot per cell, black line = median.
Font: STIX Two Text - put STIXTwoText-Regular.ttf and STIXTwoText-Bold.ttf in the folder given by --fonts.

Usage: python 04_violin_stats.py <per_cell_csv> <outdir> [fonts_dir]
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from scipy import stats

csv, OUT = sys.argv[1], sys.argv[2]
fonts = sys.argv[3] if len(sys.argv) > 3 else "fnt"
os.makedirs(OUT, exist_ok=True)
for p in ("STIXTwoText-Regular.ttf", "STIXTwoText-Bold.ttf"): fm.fontManager.addfont(os.path.join(fonts, p))
matplotlib.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'STIX Two Text','mathtext.bf':'STIX Two Text:bold',
    'mathtext.default':'regular','pdf.fonttype':42,'svg.fonttype':'none','font.family':'STIX Two Text','font.weight':'normal'})

d = pd.read_csv(csv)
ORDER = ['PBS only', '0.1% Triton', '0.01% DDM', '0.1% DDM']
LAB = {'PBS only':'PBS','0.1% Triton':'PBS +\n0.1% Triton','0.01% DDM':'PBS +\n0.01% DDM','0.1% DDM':'PBS +\n0.1% DDM'}
panels = [('mean fluorescence intensity (a.u.)', (0.78,0.25,0.72), 'OspA@@SUB@@-mRFP1 (OM integrity)'),
          ('mean fluorescence intensity (a.u.)',     (0.25,0.72,0.30), 'Cytoplasmic GFP (IM integrity)')]
def star(p): return '***' if p<0.001 else '**' if p<0.01 else '*' if p<0.05 else 'ns'
ctrl = ORDER[0]; comps = [(ctrl, c) for c in ORDER[1:]]

rows, res, kw = [], {}, []
for col, _, _ in panels:
    res[col] = {}
    g = [d.loc[d.condition == c, col].values for c in ORDER]
    h = stats.kruskal(*g); kw.append(dict(channel=col, H=h.statistic, df=len(ORDER)-1, p=h.pvalue))
    for a, b in comps:
        x = d.loc[d.condition == a, col].values; y = d.loc[d.condition == b, col].values
        u = stats.mannwhitneyu(x, y, alternative='two-sided'); p = min(u.pvalue*len(comps), 1.0); res[col][(a, b)] = p
        rows.append(dict(channel=col, control=a, comparison=b, n_control=len(x), n_comparison=len(y),
            median_control=np.median(x), median_comparison=np.median(y), median_fold_change=np.median(y)/np.median(x),
            cliffs_delta_control_vs_comparison=2*u.statistic/(len(x)*len(y))-1, p_raw=u.pvalue, p_bonferroni=p, significance=star(p)))
pd.DataFrame(rows).to_csv(f'{OUT}/statistics_CURATED.csv', index=False)
pd.DataFrame(kw).to_csv(f'{OUT}/kruskal_wallis_CURATED.csv', index=False)

def violin(ax, col, color, title):
    data = [d.loc[d.condition == c, col].values for c in ORDER]; pos = [i for i, v in enumerate(data, 1) if len(v) >= 2]
    vp = ax.violinplot([data[i-1] for i in pos], positions=pos, showextrema=False, widths=0.8)
    for b in vp['bodies']: b.set_facecolor(color); b.set_edgecolor('#444'); b.set_alpha(0.55); b.set_linewidth(0.8)
    rng = np.random.default_rng(0)
    for i, v in enumerate(data, 1):
        ax.scatter(i+rng.uniform(-.18, .18, len(v)), v, s=4, color='k', alpha=.25, lw=0, zorder=3)
        ax.hlines(np.median(v), i-.3, i+.3, color='k', lw=1.8, zorder=4)
    top = max(v.max() for v in data); step = top*0.07; y = top+step*0.6
    for j, (a, b) in enumerate(comps):
        i1, i2 = ORDER.index(a)+1, ORDER.index(b)+1; yy = y+j*step*1.35
        ax.plot([i1, i1, i2, i2], [yy-step*.25, yy, yy, yy-step*.25], color='k', lw=0.9)
        ax.text((i1+i2)/2, yy+step*0.05, star(res[col][(a, b)]), ha='center', va='center', fontsize=11)
    ax.set_xticks(range(1, len(ORDER)+1)); ax.set_xticklabels([f"{LAB[c]}\n(n={len(v)})" for c, v in zip(ORDER, data)], fontsize=8)
    ax.set_title(title, fontsize=11, fontweight='bold', pad=8); ax.set_ylabel('Mean fluorescence intensity (a. u.)', fontsize=10)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)

fig, axs = plt.subplots(1, 2, figsize=(10, 4.9)); b = OUT + '/violin_CURATED_bact_phase_omni_raw_Ylabel_STIX'
for ax, (col, c, tt) in zip(axs, panels): violin(ax, col, c, tt)
plt.tight_layout(); plt.savefig(b + '.svg')
# SVG: replace the placeholder with a tspan subscript; PDF/PNG use a mathtext subscript
t = open(b + '.svg', encoding='utf8').read()
t = t.replace('OspA@@SUB@@-mRFP1 (outer membrane)', 'OspA<tspan dy="2.4" style="font-size:7.7px">1-28</tspan><tspan dy="-2.4">-mRFP1 (outer membrane)</tspan>')
open(b + '.svg', 'w', encoding='utf8').write(t)
axs[0].set_title('OspA$_{\\mathrm{1\\text{-}28}}$-mRFP1 (outer membrane)', fontsize=11, fontweight='bold', pad=8)
plt.savefig(b + '.pdf'); plt.savefig(b + '_preview.png', dpi=200); plt.close()
print(pd.DataFrame(rows).round(4).to_string()); print(pd.DataFrame(kw))
