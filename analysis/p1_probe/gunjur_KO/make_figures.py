#!/usr/bin/env python3
"""Generate 3 publication figures directly from verified result JSONs.
No hand-written numbers: every point estimate / CI / null statistic is read
from the source JSON at runtime. Run on cloud with /usr/bin/python3 (matplotlib 3.6.3).
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

D = "/data/gunjur_A"
OUT = os.path.join(D, "figures")
os.makedirs(OUT, exist_ok=True)

PRIMARY = "paper_SD_excluded_MAIN"
SENS = "s13_6_SD_into_NR_SENSITIVITY"
COHORT_LABEL = {PRIMARY: "Primary convention (n=77)", SENS: "Sensitivity convention (n=106)"}

def load(name):
    return json.load(open(os.path.join(D, name)))

def idx_by_cohort(results):
    return {c["cohort"]: c for c in results}

# ----------------------------------------------------------------------------
# Figure 1: three-way head-to-head forest plot (NRI point + bootstrap 95% CI)
# ----------------------------------------------------------------------------
tax = idx_by_cohort(load("tax_bootstrap_ci.json")["results"])
hmm = idx_by_cohort(load("step4_bootstrap_ci.json")["results"])
ko = idx_by_cohort(load("stepK1_results.json")["bootstrap"])
kopw = idx_by_cohort(load("stepK1_pathway_results.json")["bootstrap"])

ROWS = [
    # (label, group, getter)
    ("Family",            "Taxonomy", lambda c: tax[c]["modules"]["F_family"]["point"]["nri"],             lambda c: tax[c]["modules"]["F_family"]["ci95"]["nri"]),
    ("Genus",             "Taxonomy", lambda c: tax[c]["modules"]["G_genus"]["point"]["nri"],              lambda c: tax[c]["modules"]["G_genus"]["ci95"]["nri"]),
    ("Species",           "Taxonomy", lambda c: tax[c]["modules"]["S_species"]["point"]["nri"],            lambda c: tax[c]["modules"]["S_species"]["ci95"]["nri"]),
    ("Strain",            "Taxonomy", lambda c: tax[c]["modules"]["T_strain"]["point"]["nri"],             lambda c: tax[c]["modules"]["T_strain"]["ci95"]["nri"]),
    ("KO overall PC1",    "KO",       lambda c: ko[c]["point"]["nri"],                                    lambda c: ko[c]["ci95"]["nri"]),
    ("KO Metabolism",     "KO",       lambda c: kopw[c]["modules"]["score_Metabolism"]["point"]["nri"],    lambda c: kopw[c]["modules"]["score_Metabolism"]["ci95"]["nri"]),
    ("KO Genetic info",   "KO",       lambda c: kopw[c]["modules"]["score_Genetic_Info_Processing"]["point"]["nri"], lambda c: kopw[c]["modules"]["score_Genetic_Info_Processing"]["ci95"]["nri"]),
    ("KO Env info",       "KO",       lambda c: kopw[c]["modules"]["score_Environmental_Info_Processing"]["point"]["nri"], lambda c: kopw[c]["modules"]["score_Environmental_Info_Processing"]["ci95"]["nri"]),
    ("KO Cellular",       "KO",       lambda c: kopw[c]["modules"]["score_Cellular_Processes"]["point"]["nri"], lambda c: kopw[c]["modules"]["score_Cellular_Processes"]["ci95"]["nri"]),
    ("KO Organismal",     "KO",       lambda c: kopw[c]["modules"]["score_Organismal_Systems"]["point"]["nri"], lambda c: kopw[c]["modules"]["score_Organismal_Systems"]["ci95"]["nri"]),
    ("KO Human diseases", "KO",       lambda c: kopw[c]["modules"]["score_Human_Diseases"]["point"]["nri"],  lambda c: kopw[c]["modules"]["score_Human_Diseases"]["ci95"]["nri"]),
    ("HMM module A",      "HMM",      lambda c: hmm[c]["modules"]["A"]["point"]["nri"],                   lambda c: hmm[c]["modules"]["A"]["ci95"]["nri"]),
    ("HMM module B1",     "HMM",      lambda c: hmm[c]["modules"]["B1"]["point"]["nri"],                  lambda c: hmm[c]["modules"]["B1"]["ci95"]["nri"]),
    ("HMM module B2",     "HMM",      lambda c: hmm[c]["modules"]["B2"]["point"]["nri"],                  lambda c: hmm[c]["modules"]["B2"]["ci95"]["nri"]),
]
COLOR = {"Taxonomy": "#2166ac", "KO": "#c55c1f", "HMM": "#238b45"}
GROUP_V = {name: i for i, (name, _, _, _) in enumerate(
    [(r[0], r[1], r[2], r[3]) for r in ROWS])}

fig, axes = plt.subplots(1, 2, figsize=(11.5, 8.4), sharey=True)
y = list(range(len(ROWS)))[::-1]  # top row first
for ax, cohort in zip(axes, [PRIMARY, SENS]):
    for (ypos, (label, grp, gp, gc)) in zip(y, ROWS):
        pt = gp(cohort); lo, hi = gc(cohort)
        sig = not (lo <= 0 <= hi)
        col = COLOR[grp]
        ax.plot([lo, hi], [ypos, ypos], color=col, lw=2.0 if sig else 1.2,
                alpha=0.9 if sig else 0.55, zorder=2)
        ax.scatter([pt], [ypos], s=52 if sig else 34, color=col,
                   edgecolor="black" if sig else col, linewidth=0.7,
                   zorder=3, marker="o" if sig else "D")
    ax.axvline(0, color="#555", lw=0.9, ls="--", zorder=1)
    ax.set_title(COHORT_LABEL[cohort], fontsize=11, pad=8)
    ax.set_xlabel("Category-free NRI over clinical baseline\n(point estimate, bootstrap 95% CI)", fontsize=9.5)
    ax.set_xlim(-0.42, 0.60)
    ax.set_xticks([-0.4, -0.2, 0.0, 0.2, 0.4, 0.6])
    ax.grid(axis="x", color="#eee", lw=0.6, zorder=0)
    ax.tick_params(axis="y", length=0)
axes[0].set_yticks(y)
axes[0].set_yticklabels([r[0] for r in ROWS], fontsize=9)
# group separators
for sep in [3.5, 10.5, 13.5]:
    for ax in axes:
        ax.axhline(sep, color="#ccc", lw=0.6, zorder=0)
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=COLOR[g],
                  markeredgecolor="black", markersize=8, label=g) for g in ["Taxonomy", "KO", "HMM"]]
handles.append(Line2D([0], [0], marker="D", color="w", markerfacecolor="#999",
                      markeredgecolor="#999", markersize=7, label="CI crosses 0"))
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9,
           bbox_to_anchor=(0.5, -0.015))
fig.suptitle("Three-way head-to-head: incremental NRI by representation layer", fontsize=13, y=0.985)
fig.tight_layout(rect=[0, 0.04, 1, 0.96])
p1 = os.path.join(OUT, "fig1_forest.png")
fig.savefig(p1, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("WROTE", p1)

# ----------------------------------------------------------------------------
# Figure 2: study design flow (structural, no numeric claims)
# ----------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(10, 6.6))
ax.set_xlim(0, 12); ax.set_ylim(0, 9.1); ax.axis("off")

def box(x, y, w, h, text, fc, fs=9.5, tc="#111"):
    ax.add_patch(plt.Rectangle((x, y), w, h, facecolor=fc, edgecolor="#444", lw=1.1,
                               joinstyle="round"))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs, color=tc)

def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="->", lw=1.1, color="#666"))

box(3.9, 7.3, 4.2, 0.9, "Public ICI metagenome cohort  (n=106)\nstool shotgun metagenomes", "#e8f0fb", 10)
box(0.5, 5.7, 3.0, 0.9, "Primary convention\nn=77 (SD excluded)", "#f2f2f2", 9.5)
box(8.5, 5.7, 3.0, 0.9, "Sensitivity convention\nn=106 (SD into NR)", "#f2f2f2", 9.5)
arrow(5.0, 7.3, 2.0, 6.6); arrow(7.0, 7.3, 10.0, 6.6)

box(0.4, 3.9, 3.4, 1.1, "Layer 1  Taxonomy\nCLR abundances, PC1\nfamily / genus / species / strain", "#dceaf7", 9.5)
box(4.3, 3.9, 3.4, 1.1, "Layer 2  KO function\nUHGG gene catalogue\noverall PC1 + 6 categories", "#fbe6d6", 9.5)
box(8.2, 3.9, 3.4, 1.1, "Layer 3  Curated HMMs\n115 lipid / bile-acid families\nmodules A / B1 / B2", "#ddefe2", 9.5)
for xc in [2.0, 6.0, 10.0]:
    arrow(xc, 5.7, xc, 5.0)

box(0.4, 2.0, 5.6, 1.0, "Scoring route A: reference-genome gene content\nprojected onto strain abundances", "#f7f7f7", 9)
box(6.2, 2.0, 5.4, 1.0, "Scoring route B: direct read alignment\nto the same gene families", "#f7f7f7", 9)
arrow(2.1, 3.9, 3.2, 3.0); arrow(6.0, 3.9, 5.0, 3.0)
arrow(6.0, 3.9, 8.9, 3.0); arrow(10.0, 3.9, 9.5, 3.0)

box(1.5, 0.25, 9.0, 1.25, "Evaluation: clinical baseline (ALB / LDH / NLR) + one layer\n"
    "ΔAUC, category-free NRI, IDI; stratified bootstrap B=1,000 (seed 0); gatekeeping\n"
    "Falsification: histology-stratified label permutation (B=20) + negative-control gene sets", "#fff6d9", 8.6)
arrow(3.2, 2.0, 4.5, 1.5); arrow(8.9, 2.0, 7.5, 1.5)

ax.text(6, 8.75, "Study design and analysis flow", ha="center", fontsize=13, fontweight="bold")
p2 = os.path.join(OUT, "fig2_design.png")
fig.savefig(p2, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("WROTE", p2)

# ----------------------------------------------------------------------------
# Figure 3: label-permutation null distributions (obs vs null summary)
# NOTE: source JSON stores only null summary statistics (mean, q025, q975),
#       not the 20 individual permutation values -> plot observed point and
#       the null 2.5-97.5% interval / mean, as stored. No invented points.
# ----------------------------------------------------------------------------
rob = load("step_robustness.json")
perm = idx_by_cohort(rob["permutation"])
FEATS = [
    ("Family",            "F_family", "Taxonomy"),
    ("Genus",             "G_genus", "Taxonomy"),
    ("Species",           "S_species", "Taxonomy"),
    ("Strain",            "T_strain", "Taxonomy"),
    ("KO overall PC1",    "score_KO", "KO"),
    ("HMM module A",      "ESLP_A", "HMM"),
    ("HMM module B1",     "ESLP_B1", "HMM"),
    ("HMM module B2",     "ESLP_B2", "HMM"),
    ("Neg ctrl (module D)","NEG_D", "Control"),
    ("Neg ctrl (random 3)","RAND_3", "Control"),
]
C3 = {"Taxonomy": "#2166ac", "KO": "#c55c1f", "HMM": "#238b45", "Control": "#8c8c8c"}
fig, axes = plt.subplots(1, 2, figsize=(11.5, 6.6), sharey=True)
y3 = list(range(len(FEATS)))[::-1]
for ax, cohort in zip(axes, [PRIMARY, SENS]):
    feats = perm[cohort]["features"]
    for ypos, (label, key, grp) in zip(y3, FEATS):
        v = feats[key]
        obs, lo, hi, mnv = v["obs_nri"], v["null_q025"], v["null_q975"], v["null_mean"]
        p = v["emp_p_two_sided"]
        col = C3[grp]
        ax.plot([lo, hi], [ypos, ypos], color="#bdbdbd", lw=6, solid_capstyle="butt", zorder=1)
        ax.plot([mnv, mnv], [ypos-0.22, ypos+0.22], color="#777", lw=1.4, zorder=2)
        passed = p < 0.05
        ax.scatter([obs], [ypos], s=58 if passed else 40, color=col,
                   edgecolor="black" if passed else col, linewidth=0.7, zorder=3)
        txtpos = max(hi, obs) + 0.025
        ax.text(txtpos, ypos, "p=%.3f%s" % (p, "*" if passed else ""),
                va="center", fontsize=7.8, color=col if passed else "#666")
    ax.axvline(0, color="#555", lw=0.9, ls="--", zorder=0)
    ax.set_title(COHORT_LABEL[cohort], fontsize=11, pad=8)
    ax.set_xlabel("Category-free NRI\n(obs point; null 2.5-97.5% band; null mean line)", fontsize=9.5)
    ax.set_xlim(-0.55, 0.85)
    ax.grid(axis="x", color="#eee", lw=0.6, zorder=0)
    ax.tick_params(axis="y", length=0)
axes[0].set_yticks(y3)
axes[0].set_yticklabels([f[0] for f in FEATS], fontsize=8.8)
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=C3[g],
                  markeredgecolor="black", markersize=7.5, label=g) for g in ["Taxonomy", "KO", "HMM", "Control"]]
handles.append(Line2D([0], [0], color="#bdbdbd", lw=6, label="Permutation null 95% interval"))
fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=8.5,
           bbox_to_anchor=(0.5, -0.01))
fig.suptitle("Falsification: observed NRI vs histology-stratified permutation null (B=20)",
             fontsize=12.2, y=0.985)
fig.text(0.5, 0.945, "* empirical two-sided p < 0.05; B=20 gives a resolution floor of 1/21=0.048",
         ha="center", fontsize=8, color="#555")
fig.tight_layout(rect=[0, 0.05, 1, 0.93])
p3 = os.path.join(OUT, "fig3_permutation.png")
fig.savefig(p3, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("WROTE", p3)

# manifest with source hashes for provenance
import hashlib
srcs = ["tax_bootstrap_ci.json", "step4_bootstrap_ci.json", "stepK1_results.json",
        "stepK1_pathway_results.json", "step_robustness.json"]
man = {}
for s in srcs:
    man[s] = hashlib.sha256(open(os.path.join(D, s), "rb").read()).hexdigest()
json.dump(man, open(os.path.join(OUT, "figures_sources.json"), "w"), indent=2)
print("WROTE figures_sources.json")
