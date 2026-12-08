#!/usr/bin/env python3
"""Build the offline HTML atlas from supplementary_data/ (tables are read at build time)."""
import json
import pandas as pd
from pathlib import Path

_here = Path(__file__).resolve()
nc   = _here.parents[1] if (_here.parents[1] / "supplementary_data").is_dir() else _here.parents[3]
sd   = nc / "supplementary_data"

two_axis = pd.read_csv(sd / "Supplementary_Data_1_SixCancer_TwoAxis.csv")
ties_df  = pd.read_csv(sd / "Supplementary_Data_1c_TiedTopModels_And_RankStability.csv")
models   = pd.read_csv(sd / "Supplementary_Data_2_SixCancer_ModelAtlas.csv")
drivers  = pd.read_csv(sd / "Supplementary_Data_3_TCGA_Drivers.csv")
tme_stat = pd.read_csv(sd / "Supplementary_Data_4c_TME_Sensitivity_Stats.csv")
tme_unit = pd.read_csv(sd / "Supplementary_Data_4e_TME_UnitSensitivity.csv")
cutoffs  = pd.read_csv(sd / "Supplementary_Data_6j_HCC_PatientCutoff_Sensitivity.csv")
m304     = pd.read_csv(sd / "Supplementary_Data_5b_GSE304115_ModelLevel_SourceData.csv")
hcc_same = pd.read_csv(sd / "Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv")
overview = pd.read_csv(sd / "Supplementary_Data_7_Cohort_Overview.csv")
ann12    = pd.read_csv(sd / "Supplementary_Data_12_Figure_Annotations.csv")
ext13    = pd.read_csv(sd / "Supplementary_Data_13_External_Validation_SampleScores.csv")

n_core_profiles = int(overview["core_mouse_samples"].sum())
n_core_groups   = int(overview["core_groups_5tuple"].sum())
n_core_cohorts  = int(overview["core_mouse_cohorts"].sum())
n_hcc_groups    = int(overview[overview["cancer"] == "HCC"]["core_groups_5tuple"].iloc[0])

def get_ann(fig, key):
    return ann12[(ann12["figure"] == fig) & (ann12["stat_key"] == key)].iloc[0]

a5_conf  = get_ann("Fig5a", "myc_positive_dose_confounded")
a5_same  = get_ann("Fig5a", "myc_negative_same_dose")
a5_pten  = get_ann("Results", "pten_myc_stratified")
ref_all  = pd.read_csv(sd / "Supplementary_Data_6h_ReferenceSensitivity_Summary.csv")
def ref_row(subtype, group_set, reference="matched"):
    r = ref_all[(ref_all["subtype"] == subtype) & (ref_all["reference"] == reference) & (ref_all["group_set"] == group_set)]
    assert len(r) == 1, (subtype, group_set, reference)
    return r.iloc[0]
ALL25, PUB19, NO67790 = "All 25 groups with same-study liver", "19 groups from public studies", "24 groups, without GSE67790"
COMPILED18 = "18 groups with a compiled reference"
pdac_t   = pd.read_csv(sd / "Supplementary_Data_13b_PDAC_CellOfOrigin_Tests.csv")
pdac_t   = pdac_t[pdac_t["unit"] == "Deposited counts"].set_index("cohort")
a5_free  = get_ann("Results", "interaction_unrestricted")
a5_wnt   = get_ann("Fig5d", "wnt_vs_iC1_all")
a5_wnt16 = get_ann("Fig5d", "wnt_vs_iC1_gse273806_ctnnb1")

# Pull exact external PDAC cell-of-origin summary from SD13 (Deposited counts)
pdac_ext = ext13[ext13["cohort"].isin(["GSE164180", "GSE271004"]) & ext13["group_or_model"].str.contains("Deposited counts")].copy()
pdac_ext_rows = []
for (coh, grp), sub in pdac_ext.groupby(["cohort", "group_or_model"]):
    pdac_ext_rows.append({
        "cohort": coh, "lineage": grp.replace(" (Deposited counts)", ""),
        "n": int(len(sub)), "pairs": int(sub["pairs_measured"].iloc[0]),
        "basal_med": round(float(sub["score_1"].median()), 2),
        "classical_med": round(float(sub["score_2"].median()), 2),
        "basal_first": int((sub["preferred_call"] == "Basal-like").sum()),
        "classical_first": int((sub["preferred_call"] == "Classical").sum()),
    })

icb_map = m304[m304["treatment"] == "anti-PD1 + anti-CTLA4"].set_index("model")["delta_os"].to_dict()
therapy_rows = []
for _, r in m304.iterrows():
    icb_v = icb_map.get(r["model"], None)
    therapy_rows.append({
        "model": r["model"], "treatment": r["treatment"],
        "unt_os": round(float(r["unt_surv"]), 1), "trt_os": round(float(r["median_surv"]), 1),
        "delta_os": round(float(r["delta_os"]), 1),
        "icb_delta": None if pd.isna(icb_v) else round(float(icb_v), 1),
        "base_cd8": round(float(r["base_CD8_Cytotoxic"]), 1),
        "ontrt_cc": round(float(r["CellCycle_Prolif"]), 1),
        "delta_cc": round(float(r["delta_CellCycle_Prolif"]), 1),
        "delta_luma": round(float(r["delta_LumA"]), 1),
    })

# Join strict vs tied top-1 from SD1c onto SD1 representative rows
rep_ties = ties_df[ties_df["is_fig1_representative"] == True].set_index(["cancer", "subtype"])
ta_rows = []
for _, r in two_axis.iterrows():
    rt = rep_ties.loc[(r["cancer"], r["subtype"])]
    ta_rows.append({
        "cancer": r["cancer"], "subtype": r["subtype"],
        "cohort": r["cohort"], "model": r["model"],
        "site": r["site"], "model_type": r["model_type"],
        "sample_prep": str(r["sample_prep"]),
        "samples": int(r["samples"]),
        "score": round(float(r["score"]), 2),
        "primary_normal_score": round(float(r["primary_normal_score"]), 2),
        "primary_specificity": round(float(r["primary_specificity"]), 2),
        "primary_spec_ci_lo": round(float(r["primary_spec_ci_lo"]), 2),
        "primary_spec_ci_hi": round(float(r["primary_spec_ci_hi"]), 2),
        "cross_study_normal_score": round(float(r["cross_study_normal_score"]), 2),
        "cross_study_specificity": round(float(r["cross_study_specificity"]), 2),
        "normal_ref_type": r["normal_ref_type"],
        "normal_ref_source": str(r["normal_ref_source"]),
        "normal_n_used": int(r["normal_n_used"]),
        "human_median": round(float(r["human_median"]), 2),
        "human_q25": round(float(r["human_q25"]), 2),
        "human_delta_TN": round(float(r["human_delta_TN"]), 2),
        "human_passes_20": bool(r["human_passes_20"]),
        "mouse_ecdf_holdout_pct": round(float(r["mouse_ecdf_holdout_pct"]), 1),
        "n_tied_top_groups": int(r["n_tied_top_groups"]),
        "tied_top_models": str(r["tied_top_models"]),
        "strict_top1_pct": float(rt["boot_strict_top1_pct"]),
        "tied_top1_pct": float(rt["boot_tied_or_top1_pct"]),
        "reliability": str(rt["human_reliability_flag"]),
    })

m_clean = models[["cancer", "subtype", "cohort", "model", "site", "model_type", "samples", "score", "human_median", "first"]].copy()
def exclusion_reason(row):
    reasons = []
    if row.samples < 3:
        reasons.append("Fewer than three profiles")
    for key, label in (("normal", "Normal tissue"), ("metastasis", "Metastasis"),
                       ("hyperplasia", "Hyperplasia"), ("PIN", "Prostatic intraepithelial neoplasia"),
                       ("Small Intestine", "Small-intestinal site"), ("Castrate", "Castrate condition")):
        if key.casefold() in row.site.casefold():
            reasons.append(label)
    if "EGFR_OFF" in row.model:
        reasons.append("EGFR withdrawal")
    if row.cohort == "GSE289099":
        reasons.append("Tumour histology unconfirmed")
    return " / ".join(reasons)

m_clean["exclusion_reason"] = [exclusion_reason(r) for r in m_clean.itertuples()]
m_clean["eligible"] = m_clean["exclusion_reason"].eq("")
pool = m_clean.loc[m_clean["eligible"]]
ranks = pool.groupby(["cancer", "subtype"])["score"].rank(ascending=False, method="min")
m_clean["eligible_rank"] = pd.Series(
    [int(ranks[i]) if i in ranks.index else None for i in m_clean.index], index=m_clean.index, dtype=object)
keys = ["cancer", "subtype", "cohort", "model", "site", "model_type"]
def key_set(frame):
    return set(frame[keys].itertuples(index=False, name=None))
leaders = m_clean[m_clean["eligible_rank"] == 1]
assert key_set(leaders) == key_set(ties_df)
assert key_set(two_axis) <= key_set(leaders)
assert set(leaders.groupby(["cancer", "subtype"]).size().items()) == set(
    two_axis.set_index(["cancer", "subtype"])["n_tied_top_groups"].items())
m_clean["input_units"] = m_clean["cohort"].map(
    {"GSE164758": "FPKM", "GSE84447": "FPKM", "GSE289099": "RPKM"}).fillna("Count-scale expression")
m_clean["score_units"] = "Gene-pair vote score (0–100), deposited input"
m_clean["score"] = m_clean["score"].round(2)
m_clean["human_median"] = m_clean["human_median"].round(2)

## HCC only: difference from matched same-study liver. Groups that are not in Fig. 6 have no value.
gain_keys = ["subtype", "cohort", "model", "site", "model_type"]
gain = hcc_same.set_index(gain_keys)["tumour_minus_matched"].to_dict()
assert len(gain) == len(hcc_same) == 75
m_clean["liver_gain"] = pd.Series(
    [round(float(gain[k]), 2) if c == "HCC" and k in gain else None
     for c, k in zip(m_clean["cancer"], m_clean[gain_keys].itertuples(index=False, name=None))], index=m_clean.index, dtype=object)
assert int(m_clean["liver_gain"].notna().sum()) == 75
m_clean["tissue_note"] = ["GEO: liver extract; tumour dissection not reported" if c == "GSE67790" else "" for c in m_clean["cohort"]]

swap_rows = []
for st, pairs in [("iC1", [("This study", "AKT_MYC"), ("GSE242953", "FGF19_MYC"), ("GSE242953", "P53_MYC"), ("This study", "MYC_Alb"),
                           ("GSE130668", "HBs-HepR"), ("GSE215098", "MYC_Alb")]),
                  ("iC2", [("GSE67790", "DEN"), ("GSE220575", "DIAMOND-HCC"), ("GSE261316", "Ctnnb1_MET")]),
                  ("iC3", [("GSE215753", "RAS_AKT")])]:
    for coh, mod in pairs:
        rr = hcc_same[(hcc_same["subtype"] == st) & (hcc_same["cohort"] == coh) & (hcc_same["model"] == mod)].iloc[0]
        note = {"DEN": "GEO describes these samples as liver extract and does not report tumour dissection",
                "DIAMOND-HCC": "Equal to its matched liver",
                "Ctnnb1_MET": "Tied for the highest iC2 score, but lower than its own liver",
                "HBs-HepR": "Matched reference: HBsAg-positive liver at 12 months (n = 3); histology not reported"}.get(mod, "")
        if (coh, mod) == ("GSE215098", "MYC_Alb"):
            note = "Paired peritumour liver from the same mice"
        if st == "iC3":
            note = "Reaches patient Q25. Patient iC3 tumours are poorly separated from iC2"
        swap_rows.append({
            "subtype": st, "cohort": coh, "model": mod, "n": int(rr["n"]),
            "tumour_median": round(float(rr["tumour_median"]), 2),
            "control_median": round(float(rr["control_median"]), 2) if rr["has_compiled_reference"] else None,
            "delta": round(float(rr["tumour_minus_control"]), 2) if rr["has_compiled_reference"] else None,
            "matched_group": f'{rr["matched_group"]} (n={int(rr["matched_n"])})',
            "matched_median": round(float(rr["matched_median"]), 2), "delta_m": round(float(rr["tumour_minus_matched"]), 2),
            "rk_abs": int(rr["rank25_tumour_score"]), "rk_m": int(rr["rank25_matched_gain"]), "flag": note,
        })
den_tie = ties_df[(ties_df["cancer"] == "HCC") & (ties_df["subtype"] == "iC2") & (ties_df["model"] == "DEN_CCL4")].iloc[0]
pub2 = ref_row("iC2", PUB19)
def cutoff_row(subtype, measure, matrix, group_set="All 25 groups with same-study liver"):
    r = cutoffs[(cutoffs["subtype"] == subtype) & (cutoffs["measure"] == measure) & (cutoffs["patient_matrix"] == matrix) & (cutoffs["group_set"] == group_set)]
    assert len(r) == 1, (subtype, measure, matrix)
    return r.iloc[0]
loo2, both_star, both_rsem = cutoff_row("iC2", "Reach patient Q25", "STAR"), cutoff_row("iC1", "Meet both criteria", "STAR"), cutoff_row("iC1", "Meet both criteria", "RSEM")
loo_text = f"{int(loo2['loo_n_min'])}&ndash;{int(loo2['loo_n_max'])} when one of {int(loo2['n_patients'])} patients is left out"
sex_df = pd.read_csv(sd / "Supplementary_Data_10j_GSE273806_SexComparison.csv")
sex1 = sex_df[(sex_df["genotype"] == "Ctnnb1_MYC_p53R172H_Cdkn2a_Pten") & (sex_df["subtype"] == "iC1")].iloc[0]
ic2m, ic2x, ic2c = ref_row("iC2", ALL25), ref_row("iC2", NO67790), ref_row("iC2", COMPILED18, "compiled")
ic1m, ic3m = ref_row("iC1", ALL25), ref_row("iC3", ALL25)
g67 = hcc_same[(hcc_same["subtype"] == "iC2") & (hcc_same["cohort"] == "GSE67790")].iloc[0]
assert int(ic2m["above_reference"]) == 1 and int(ic2x["above_reference"]) == 0 and float(g67["tumour_minus_matched"]) > 0
both1 = hcc_same[(hcc_same["subtype"] == "iC1") & (hcc_same["tumour_minus_matched"] >= 20 - 1e-9) & (hcc_same["tumour_minus_patient"] >= -20 - 1e-9)]
assert len(both1) == int(ic1m["meeting_both_criteria"])
n_public_both1 = int((both1["cohort"] != "This study").sum())

tme_order = ["CD8_Cytotoxic", "IFNg_AntigenPres", "CAF_TGFb_Stroma", "Macrophage_Myeloid",
             "CellCycle_Prolif", "CellCycle_NoOverlap", "Housekeeping_Ctrl", "Ribosomal_Ctrl", "OXPHOS_Ctrl"]
tme_core = tme_stat[tme_stat["tme_program"].isin(tme_order)].copy()
tme_core["ord"] = tme_core["tme_program"].map({k: i for i, k in enumerate(tme_order)})
tme_core = tme_core.sort_values("ord").drop(columns=["ord"])
drv_totals = drivers.drop_duplicates(["cancer", "subtype"]).groupby("cancer")["n_patients"].sum().to_dict()

g271_d = [x for x in pdac_ext_rows if x["cohort"] == "GSE271004" and x["lineage"] == "Ductal"][0]
g271_a = [x for x in pdac_ext_rows if x["cohort"] == "GSE271004" and x["lineage"] == "Acinar"][0]
g164_d = [x for x in pdac_ext_rows if x["cohort"] == "GSE164180" and x["lineage"] == "Ductal"][0]
g164_a = [x for x in pdac_ext_rows if x["cohort"] == "GSE164180" and x["lineage"] == "Acinar"][0]

# ---- values quoted in the page text, all read from the supplementary tables ----
sd0   = pd.read_csv(sd / "Supplementary_Data_0_Master_Sample_Manifest.csv")
sd9   = pd.read_csv(sd / "Supplementary_Data_9_Classifier_Validation.csv")
path5 = pd.read_csv(sd / "Supplementary_Data_10e_Human_iCluster_PathwayFrequencies.csv").set_index("alteration")

def half_up(x, d=1):                                  # 61.875 -> 61.9 and 33.25 -> 33.3, as in the paper
    return f"{int(float(x) * 10**d + 0.5 + 1e-9) / 10**d:.{d}f}" if x >= 0 else "\u2212" + half_up(-x, d)
def signed(x, d=1):
    return ("+" if x >= 0 else "") + half_up(x, d)
def one(df, what):
    assert len(df) == 1, f"{what}: expected one row, found {len(df)}"
    return df.iloc[0]
def drv(cancer, st, gene, d=1):
    r = one(drivers[(drivers["cancer"] == cancer) & (drivers["subtype"] == st) & (drivers["gene"] == gene)], (cancer, st, gene))
    return half_up(r["alt_pct"], d), int(round(r["alt_pct"] * r["n_patients"] / 100)), int(r["n_patients"])
def narrow(cancer, st, gene):
    r = one(drivers[(drivers["cancer"] == cancer) & (drivers["subtype"] == st) & (drivers["gene"] == gene)], (cancer, st, gene))
    return half_up(r["narrow_pct"]) + "%"
def pct(cancer, st, gene):
    return drv(cancer, st, gene)[0] + "%"
def grp(cancer, st, **where):
    q = models[(models["cancer"] == cancer) & (models["subtype"] == st)]
    for k, v in where.items():
        q = q[q[k] == v]
    return one(q, (cancer, st, where))
def top(cancer, st):
    return one(two_axis[(two_axis["cancer"] == cancer) & (two_axis["subtype"] == st)], (cancer, st))
def span(values, d=1):
    lo, hi = half_up(min(values), d), half_up(max(values), d)
    return lo if lo == hi else f"{lo}\u2013{hi}"
def ext(cohort, group):
    q = ext13[(ext13["cohort"] == cohort) & (ext13["group_or_model"] == group)]
    assert len(q), (cohort, group)
    return q
def desmoplasia(group):
    v = ext("GSE112774", group)["published_phenotype"].unique()
    assert len(v) == 1 and "desmoplasia" in v[0]
    return v[0].split()[-1]
def kv(row):
    return dict(x.split("=", 1) for x in str(row["ci_or_extra"]).split("|"))

n_holdout  = int(overview["human_holdout_n"].sum())
n_therapy  = int(sd0["atlas_role"].str.startswith("External_therapy").sum())
n_brca_nl  = int(drivers[(drivers["cancer"] == "BRCA") & (drivers["subtype"] == "Normal")]["n_patients"].iloc[0])
drv_label  = {k: f"{k} (n={int(v):,}" + (f", including {n_brca_nl} Normal-like)" if k == "BRCA" else ")") for k, v in drv_totals.items()}
defs = pd.read_csv(sd / "Supplementary_Data_9e_Centroid_Score_Definitions.csv")
all_centroids = defs[defs["centroid"] == "All orthologues"].groupby("cancer")[["raw_auc", "margin_auc"]].median()
auroc_rng  = (sd9["gene_order_auc"].min(), sd9["gene_order_auc"].max())
flag       = one(ties_df[(ties_df["cancer"] == "HCC") & (ties_df["subtype"] == "iC3")], "HCC iC3")["human_reliability_flag"]
ic23_auc   = flag.split("AUC = ")[1].split(" ")[0]
n_within   = int((two_axis["normal_ref_type"] == "within_study").sum())
n_cross    = int((two_axis["normal_ref_type"] == "cross_study").sum())
low_rows   = two_axis[~two_axis["human_passes_20"].astype(bool)]
n_low      = len(low_rows)
n_diff     = int(low_rows["described_as_differentiated"].astype(bool).sum())
low_other  = low_rows[~low_rows["described_as_differentiated"].astype(bool)]
assert len(low_other) == 1 and n_diff == int(two_axis["described_as_differentiated"].astype(bool).sum())
other_low  = " ".join(low_other[["cancer", "subtype"]].iloc[0])
tru_row, tru_ci = top("LUAD", "TRU"), kv(get_ann("Fig3b", "luad_tru_two_arm"))
tru_ext    = grp("LUAD", "TRU", cohort="GSE193895", model="Normal_Lung")["score"]
tru_text   = (f"{signed(tru_row['primary_specificity'], 2)} [W] (n={int(tru_row['normal_n_used'])}, two-arm CI "
              f"{signed(float(tru_ci['ci_lo']), 1)} to {signed(float(tru_ci['ci_hi']), 1)}) | {signed(tru_row['cross_study_specificity'], 2)} pooled | "
              f"{signed(tru_row['score'] - tru_ext, 2)} GSE193895 only")
tru_units = pd.read_csv(sd / "Supplementary_Data_2e_LUAD_TRU_ReferencesByUnit.csv")
ext_length = one(tru_units[(tru_units["units"] == "Length_all") & (tru_units["reference_cohort"] == "GSE193895")], "external length-scaled lung")
luad_ranks = pd.read_csv(sd / "Supplementary_Data_2f_LUAD_ProxProlifCandidates.csv")
unit_winners = luad_ranks[luad_ranks["rank"] == 1].set_index("units")
pp_native, pp_proxy = unit_winners.loc["Deposited"], unit_winners.loc["Count_proxy_all"]
source_winner = unit_winners.loc["Count_proxy_source"]
cal = pd.read_csv(sd / "Supplementary_Data_2g_LUAD_PatientThresholdSensitivity.csv")
loo = cal[(cal.analysis == "Leave one patient out") & (cal.mouse_units == "Count_proxy_all")]
unit_note = (f"With length-normalised counts, the TRU difference from external lung is {signed(ext_length['difference'], 2)} "
             f"(95% interval {signed(ext_length['ci_low'], 2)} to {signed(ext_length['ci_high'], 2)}). For proximal-proliferative, "
             f"the deposited-unit leader is {pp_native['model']} ({pp_native['score']:g}); the all-transcript count-proxy leader "
             f"is {pp_proxy['model']} ({pp_proxy['score']:g}). Using the lengths reported by GSE164758 restores "
             f"{source_winner['model']} ({source_winner['score']:g}) to first place. The EGFR-on group qualifies "
             f"in {int(loo.egfr_on_passes.sum())}/{len(loo)} leave-one-patient-out comparisons under the all-transcript count proxy. See Tables S2d–S2h.")
hcc_pairs = pd.read_csv(sd / "Supplementary_Data_6k_HCC_PairedPatients.csv")
ic2_pairs = hcc_pairs.loc[hcc_pairs["subtype"] == "iC2", "difference"]
paired_note = (f"Among {len(ic2_pairs)} patients with paired iC2 tumour and liver, scores were lower in {(ic2_pairs < 0).sum()} "
               f"tumours and equal in {(ic2_pairs == 0).sum()} (median difference {signed(ic2_pairs.median(), 2)}).")
paired_ic2 = hcc_pairs[hcc_pairs.subtype == "iC2"]
held_ic2 = paired_ic2[paired_ic2.classifier_split == "Held out"]
confirmed = hcc_same[(hcc_same.subtype == "iC2") & (hcc_same.cohort != "GSE67790")]
paired_note += (f" All {len(held_ic2)} held-out iC2 tumours scored lower. Paired liver scores spanned "
                f"{paired_ic2.liver_score.min():g}–{paired_ic2.liver_score.max():g}. Excluding GSE67790, "
                f"{int((confirmed.tumour_median >= confirmed.human_q25).sum())}/{len(confirmed)} mouse groups reached patient Q25 "
                f"and {int((confirmed.tumour_minus_matched > 0).sum())}/{len(confirmed)} exceeded matched liver.")
tme_ix     = tme_stat.set_index("tme_program")
def tme_nofacs(k):
    r = tme_ix.loc[k]
    return f"{int(r['cancers_neg_tpm_noFACS'])}/6 (P={half_up(r['cancer6_wilcox_p_tpm_noFACS'], 3)})"
assert tme_nofacs("CD8_Cytotoxic") == tme_nofacs("IFNg_AntigenPres")
tme3 = tme_unit[tme_unit["tme_program"].isin(["CD8_Cytotoxic", "IFNg_AntigenPres", "CAF_TGFb_Stroma"])]
n_versions, low_min = tme3["version"].nunique(), int(tme3["cancers_lower"].min())
gap_cols = [c for c in tme3.columns if c.startswith("gap_")]
assert len(gap_cols) == 6 and n_versions == 5 and [c for c in gap_cols if (tme3[c] >= 0).any()] == ["gap_PRAD"]
tme_versions = f"In all {n_versions} ways of handling expression units and gene length, each of the three scores is lower in at least {low_min} of 6 cancers. PRAD is the only exception (Table S4e)."
tme_text   = f"CAF {tme_nofacs('CAF_TGFb_Stroma')}; CD8 and IFN-&gamma; {tme_nofacs('CD8_Cytotoxic')}"
tme_names  = {k: (f"{v} ({int(tme_ix.loc[k, 'n_genes'])}/12)" if k != "CellCycle_NoOverlap" else f"{v} ({int(tme_ix.loc[k, 'n_genes'])} genes)")
              for k, v in {"CD8_Cytotoxic": "CD8-Related", "IFNg_AntigenPres": "IFN-\u03b3 / Antigen Pres.", "CAF_TGFb_Stroma": "CAF / TGF-\u03b2",
                           "Macrophage_Myeloid": "Myeloid / Macrophage", "CellCycle_Prolif": "Cell Cycle / Prolif.",
                           "CellCycle_NoOverlap": "Proliferation Non-Overlap", "Housekeeping_Ctrl": "Housekeeping Ctrl",
                           "Ribosomal_Ctrl": "Ribosomal Ctrl", "OXPHOS_Ctrl": "OXPHOS Ctrl"}.items()}
chemo, tram, tshift = (get_ann("Fig7c", "chemo_base_cd8_vs_dOS"), get_ann("Fig7d", "trametinib_ontrt_abs_CC_vs_dOS"),
                       get_ann("Fig7d", "trametinib_paired_shift_LumA_vs_zero"))
n_trt      = m304.groupby("treatment").size().to_dict()
e0771_icb  = one(m304[(m304["treatment"] == "anti-PD1 + anti-CTLA4") & (m304["model"] == "E0771")], "E0771 ICB")["delta_os"]

bm   = {s: grp("HCC", s, cohort="GSE273806", model="Ctnnb1_MYC", model_type="GEMM") for s in ("iC1", "iC3")}
assert bm["iC3"]["score"] == max(grp("HCC", s, cohort="GSE273806", model="Ctnnb1_MYC", model_type="GEMM")["score"] for s in ("iC1", "iC2", "iC3"))
ic1t = top("HCC", "iC1"); assert ic1t["model"] == "Ctnnb1_Cdkn2a_Pten"
apc  = ext("GSE307773", "Apc"); apc_cms1 = int((apc["preferred_call"] == "CMS1").sum())
bt, btp = ext("GSE112774", "BT (Tumour)"), ext("GSE112774", "BTPRZ (Tumour)")
hrp, hrp2, hrn = ext("GSE206068", "B1/P/Rbf"), ext("GSE206068", "P/Rbf"), ext("GSE206068", "B1/P")
luma = [grp("BRCA", "LumA", model="MMTV-PYMT")["score"], grp("BRCA", "LumA", model="MMTV-NEU")["score"], hrp["score_3"].median(), hrp2["score_3"].median()]
basal, pbl = top("BRCA", "Basal"), top("PAAD", "Basal-like")
core_bl = models[(models["cancer"] == "PAAD") & (models["subtype"] == "Basal-like")]["score"].max()
pp   = models[(models["cancer"] == "LUAD") & (models["subtype"] == "Prox_Prolif") & models["model"].isin(["Kras;Lkb1", "Kras;Keap1;Lkb1"])]["score"]
egfr = models[(models["cancer"] == "LUAD") & (models["subtype"] == "TRU") & models["model"].str.contains("EGFR_ON", regex=False)]["score"]
pr   = models[(models["cancer"] == "PRAD") & (models["subtype"] == "mRNA2") & (models["cohort"] == "GSE90891") & (models["samples"] >= 3)]
dko, tko = pr[pr["model"] == "Pten;Rb1 (DKO)"]["score"], pr[pr["model"] == "Pten;Rb1;Trp53 (TKO)"]["score"]
m2t, m1t = top("PRAD", "mRNA2"), top("PRAD", "mRNA1"); assert m2t["model"] == "MYC;Pten (BMPC)"
apc_p, apc_k, apc_n = drv("CRC", "CMS2", "APC")
pten_ic1 = path5.loc["PTEN alone", "iC1"]
assert pten_ic1.startswith("0/") and g271_d["basal_med"] - pbl["primary_normal_score"] >= 20 and g271_d["basal_med"] - pbl["human_median"] >= -20   # claims made in the text below


# ---- Locked panels, orthologue dictionary & bundled demo for Tab 5 Web Scorer ----
lp_dir = nc / "locked_panels"
panel_specs = [
    ("HCC", "HCC — TCGA iClusters (iC1, iC2, iC3)", "HCC", "HCC_learned_gene_pairs.csv", "core"),
    ("CRC", "CRC — Consensus Molecular Subtypes (CMS1–4)", "CRC", "CRC_learned_gene_pairs.csv", "core"),
    ("BRCA", "BRCA — PAM50 (Basal, Her2, LumA, LumB)", "BRCA", "BRCA_learned_gene_pairs.csv", "core"),
    ("PAAD", "PAAD — Moffitt (Basal-like, Classical)", "PAAD", "PAAD_learned_gene_pairs.csv", "core"),
    ("LUAD", "LUAD — Expression Subtypes (TRU, Prox_Prolif, Prox_Inflam)", "LUAD", "LUAD_learned_gene_pairs.csv", "core"),
    ("PRAD", "PRAD — TCGA mRNA Subtypes (mRNA1, mRNA2, mRNA3)", "PRAD", "PRAD_learned_gene_pairs.csv", "core"),
    ("HCC_HuMo", "HCC — HuMo Cross-Species Classes (HuMo1–4)", "HCC", "HCC_HuMo_learned_gene_pairs.csv", "Hoshida/HuMo/Lee/Woo:HuMo"),
    ("HCC_Hoshida", "HCC — Hoshida Subclasses (S1, S2, S3)", "HCC", "HCC_Hoshida_learned_gene_pairs.csv", "Hoshida/HuMo/Lee/Woo:Hoshida"),
    ("HCC_LeeSurvival", "HCC — Lee Survival Subclasses (A, B)", "HCC", "HCC_LeeSurvival_learned_gene_pairs.csv", "Hoshida/HuMo/Lee/Woo:Lee"),
    ("HCC_WooCCLike", "HCC — Woo Cholangiocarcinoma-like (CC_like, HCC_like)", "HCC", "HCC_WooCCLike_learned_gene_pairs.csv", "Hoshida/HuMo/Lee/Woo:Woo"),
]
sd11 = pd.read_csv(sd / "Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv")
web_panels = {}
for pid, plabel, pcancer, pfile, pmode in panel_specs:
    pdf = pd.read_csv(lp_dir / pfile)
    pairs = pdf[["class_a", "class_b", "gene_a", "gene_b"]].to_dict(orient="records")
    classes = sorted(set(pdf["class_a"]).union(set(pdf["class_b"])))
    refs = {}
    if pmode == "core":
        for cl in classes:
            r_ta = two_axis[(two_axis["cancer"] == pcancer) & (two_axis["subtype"] == cl)].iloc[0]
            refs[cl] = {
                "human_median": round(float(r_ta["human_median"]), 2),
                "human_q25": round(float(r_ta["human_q25"]), 2),
                "atlas_normal": round(float(r_ta["pooled_ref_normal_score"]), 2),
                "human_delta_TN": round(float(r_ta["human_delta_TN"]), 2),
            }
    else:
        tax_key = pmode.split(":")[1]
        sub11 = sd11[sd11["taxonomy"].str.contains(tax_key, case=False, na=False)]
        for cl in classes:
            # match subtype name flexibly (e.g. CC_like vs CCL, Surv_A vs A)
            m11 = sub11[sub11["subtype"] == cl]
            if len(m11) == 0:
                m11 = sub11[sub11["subtype"].str.replace("_", "").str.lower() == cl.replace("_", "").lower()]
            if len(m11) == 1:
                rr = m11.iloc[0]
                refs[cl] = {
                    "human_median": round(float(rr["human_T_median"]), 2),
                    "human_q25": None,
                    "atlas_normal": round(float(rr["mouse_N_median"]), 2),
                    "human_delta_TN": round(float(rr["human_delta_TN"]), 2),
                }
            else:
                refs[cl] = {"human_median": None, "human_q25": None, "atlas_normal": None, "human_delta_TN": None}
    web_panels[pid] = {"label": plabel, "cancer": pcancer, "classes": classes, "pairs": pairs, "refs": refs}

orth_df = pd.read_csv(nc / "R/panel_mouse_human_orthologues.csv")
orth_lut = {str(r["mouse_symbol"]).strip().lower(): str(r["human_symbol"]).strip() for _, r in orth_df.iterrows()}
for hs in orth_df["human_symbol"].unique():
    orth_lut[str(hs).strip().lower()] = str(hs).strip()

demo_luad_csv = (nc / "examples/example_luad_gse84447_expr.csv").read_text(encoding="utf-8")

payload = {
    "meta": {"core_profiles": n_core_profiles, "core_groups": n_core_groups, "core_cohorts": n_core_cohorts, "hcc_groups": n_hcc_groups},
    "overview": overview.round(3).to_dict(orient="records"),
    "two_axis": ta_rows,
    "ties": ties_df.astype(object).where(ties_df.notna(), None).to_dict(orient="records"),
    "rank_swaps": swap_rows,
    "pdac_external": pdac_ext_rows,
    "models": m_clean.to_dict(orient="records"),
    "drivers": drivers.round(1).to_dict(orient="records"),
    "drv_totals": {k: int(v) for k, v in drv_totals.items()},
    "tme_stats": tme_core.astype(object).where(tme_core.notna(), None).to_dict(orient="records"),
    "therapy": therapy_rows,
    "ic23_auc": ic23_auc,
    "tme_names": tme_names,
    "web_panels": web_panels,
    "orth_lut": orth_lut,
    "demo_luad_csv": demo_luad_csv,
    "paradoxes": [
        {"cancer": "HCC", "subtype": "iC1 / iC2 / iC3",
         "human_driver": f"CTNNB1 mutated in {pct('HCC','iC1','CTNNB1')} of iC1, {pct('HCC','iC2','CTNNB1')} of iC2 and {pct('HCC','iC3','CTNNB1')} of iC3 patients with mutation data (n={int(drv_totals['HCC'])}; iC2 vs iC3, Fisher P={float(get_ann('Fig4a', 'ctnnb1_ic2_vs_ic3')['nominal_p']):.2f})",
         "mouse_expected": f"Ctnnb1;MYC tumours (GSE273806, n={int(bm['iC3']['samples'])}) score highest on iC3 ({half_up(bm['iC3']['score'])}; iC1 {half_up(bm['iC1']['score'])}), consistent with the human difference between iC3 and iC1",
         "mouse_actual": f"Ctnnb1;Cdkn2a;Pten scores highest on iC1 ({half_up(ic1t['score'])}), although CTNNB1 mutations are uncommon and PTEN alterations were not found in iC1 patients ({pten_ic1})",
         "mechanism": f"In {int(a5_pten['n'])} Ctnnb1-positive GSE273806 genotypes, Pten deletion and AAV-Cre dose cannot be separated among MYC-positive genotypes (difference {signed(a5_conf['effect'])} points). "
                      f"MYC-negative genotypes all received one dose ({signed(a5_same['effect'])} points), but only one had intact Pten. Permutation P values do not account for dose and are descriptive. "
                      f"On iC2, {int(ic2m['groups_reaching_patient_q25'])} of {int(ic2m['n_groups'])} groups ({loo_text}; {int(pub2['groups_reaching_patient_q25'])} of {int(pub2['n_groups'])} from public studies) reach patient Q25, but only one is above its matched same-study liver: GSE67790 ({signed(g67['tumour_minus_matched'])} points, one gene pair). Its tumour dissection is not reported. "
                      f"One genotype combines males and females whose iC1 scores differ ({half_up(sex1['median_male'], 2)} vs {half_up(sex1['median_female'], 2)}); sex and cohort cannot be separated."},
        {"cancer": "CRC", "subtype": "CMS2 / CMS4",
         "human_driver": f"TCGA COAD/READ with mutation data (n={int(drv_totals['CRC'])}): CMS2 APC {apc_p}% ({apc_k}/{apc_n}); CMS1 BRAF {pct('CRC','CMS1','BRAF')} vs CMS4 {pct('CRC','CMS4','BRAF')}",
         "mouse_expected": f"Apc-mutant models (core colon AK group median CMS2 {half_up(grp('CRC','CMS2',cohort='GSE218776',model='AK',site='Colon')['score'])}; {apc_cms1}/{len(apc)} Apc tumours score highest on CMS1 in GSE307773)",
         "mouse_actual": f"GSE112774 BT ({desmoplasia('BT (Tumour)')} desmoplasia: CMS4 {half_up(bt['score_4'].median())}, {int((bt['preferred_call'] == 'CMS4').sum())}/{len(bt)}) vs "
                         f"BTPRZ ({desmoplasia('BTPRZ (Tumour)')} desmoplasia: CMS4 {half_up(btp['score_4'].median())}, {int((btp['preferred_call'] == 'CMS4').sum())}/{len(btp)})",
         "mechanism": "The eligible Apc-mutant mouse colon groups do not reach human CMS2. In GSE112774, BTPRZ had more published desmoplasia than BT but a lower CMS4 score."},
        {"cancer": "BRCA", "subtype": "LumA vs Basal",
         "human_driver": f"PIK3CA {pct('BRCA','LumA','PIK3CA')}, CDH1 {pct('BRCA','LumA','CDH1')}, GATA3 {pct('BRCA','LumA','GATA3')} (LumA); TP53 {pct('BRCA','Basal','TP53')} (Basal; n={int(drv_totals['BRCA']) - n_brca_nl:,}, excluding Normal-like)",
         "mouse_expected": f"MMTV-PyMT, MMTV-Neu and two GSE206068 hormone-receptor-positive models (LumA {span(luma)} vs normal gland {half_up(top('BRCA','LumA')['primary_normal_score'])})",
         "mouse_actual": f"Top Basal group: {basal['model']} ({half_up(basal['score'])}, {signed(basal['primary_specificity'])} vs normal gland). Relative luminal margin: HR+ {half_up(hrp['derived_metric'].median())} and {half_up(hrp2['derived_metric'].median())}; HR\u2212 {half_up(hrn['derived_metric'].median())}",
         "mechanism": "The relative luminal margin, max(LumA, LumB) \u2212 max(Basal, HER2), separates HR+ from HR\u2212 models in GSE206068, but LumA scores remain far below normal mammary gland."},
        {"cancer": "PAAD", "subtype": "Basal-like vs Classical (+ External Cell-of-Origin)",
         "human_driver": f"KRAS {pct('PAAD','Basal-like','KRAS')}/{pct('PAAD','Classical','KRAS')}, TP53 {pct('PAAD','Basal-like','TP53')}/{pct('PAAD','Classical','TP53')} (Basal-like/Classical; n={int(drv_totals['PAAD'])}); highest core-pool Basal-like score {half_up(core_bl)}",
         "mouse_expected": f"External Kras/Trp53 cell-of-origin cohorts, not used to rank the core groups (GSE164180 n={g164_a['n'] + g164_d['n']}; GSE271004 n={g271_a['n'] + g271_d['n']} untreated primary tumours; {g271_d['pairs']}/20 pairs)",
         "mouse_actual": f"GSE271004 ductal Basal-like = {half_up(g271_d['basal_med'])} ({g271_d['basal_first']}/{g271_d['n']} first; {signed(g271_d['basal_med'] - pbl['primary_normal_score'])} vs cross-study normal pancreas, "
                         f"{signed(g271_d['basal_med'] - pbl['human_median'])} vs patient median, so it meets both criteria). Classical, acinar minus ductal: {signed(g164_a['classical_med'] - g164_d['classical_med'])} (GSE164180) and {signed(g271_a['classical_med'] - g271_d['classical_med'])} (GSE271004)",
         "mechanism": f"Acinar-origin tumours had higher Classical scores in both cohorts (exact P={pdac_t.loc['GSE164180','exact_p']:.3f} and {pdac_t.loc['GSE271004','exact_p']:.2f}; post hoc stratified P={pdac_t.loc['Both, stratified by cohort','exact_p']:.3f}), but {g271_a['basal_first']} of {g271_a['n']} acinar-origin GSE271004 tumours still scored highest on Basal-like."},
        {"cancer": "LUAD", "subtype": "TRU / Prox_Prolif (FACS-Sorted Boundary)",
         "human_driver": f"EGFR {pct('LUAD','TRU','EGFR')} (TRU); KRAS {pct('LUAD','Prox_Prolif','KRAS')}, STK11 {pct('LUAD','Prox_Prolif','STK11')} and KEAP1 {pct('LUAD','Prox_Prolif','KEAP1')} (Prox_Prolif; n={int(drv_totals['LUAD'])})",
         "mouse_expected": f"Kras;Lkb1 and Kras;Keap1;Lkb1 (Prox_Prolif {span(pp)}); EGFR-on lesions, which also lack Rb1 and Trp53 (TRU {span(egfr)})",
         "mouse_actual": f"GSE84447 FACS-sorted Kras;Trp53, TRU {half_up(tru_row['score'], 2)}: {tru_text}",
         "mechanism": unit_note},
        {"cancer": "PRAD", "subtype": "mRNA2 / mRNA1",
         "human_driver": f"ERG fusion {pct('PRAD','mRNA2','ERG_fusion')} and PTEN loss {pct('PRAD','mRNA2','PTEN_loss')} ({narrow('PRAD','mRNA2','PTEN_loss')} without single-copy loss) (mRNA2); SPOP {pct('PRAD','mRNA1','SPOP')} and FOXA1 {pct('PRAD','mRNA1','FOXA1')} (mRNA1; n={int(drv_totals['PRAD'])})",
         "mouse_expected": f"GSE289099 engineered prostate tissue, histology not confirmed: ERG on ({half_up(grp('PRAD','mRNA2',model='ERG_ON;Pten+/-')['score'])}) vs ERG off ({half_up(grp('PRAD','mRNA2',model='ERG_OFF;Pten+/-')['score'])})",
         "mouse_actual": f"MYC;Pten ({half_up(m2t['score'])}, {signed(m2t['primary_specificity'])} vs same-study normal); Pten;Rb1 ({span(dko)}); Pten;Rb1;Trp53 ({span(tko)}); groups with at least three samples",
         "mechanism": f"PTEN loss is also most frequent in mRNA2, so Pten-deficient models that reach mRNA2 partly agree with human genetics. The best mRNA1 score is {half_up(m1t['score'])} (percentile {half_up(m1t['mouse_ecdf_holdout_pct'])})."}
    ]
}

html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Pan-Cancer Mouse-to-Human Molecular Subtype Benchmark Atlas (6 Cancers)</title>
<style>
  :root {{ --ink:#0f172a; --muted:#64748b; --border:#e2e8f0; --accent:#2563eb; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Arial,sans-serif; background:#f8fafc; color:var(--ink); line-height:1.45; }}
  header {{ background:linear-gradient(135deg,#0f172a 0%,#1e3a5f 100%); color:#fff; padding:24px 32px; }}
  header h1 {{ margin:0 0 6px; font-size:21px; font-weight:700; }}
  header p {{ margin:0; color:#cbd5e1; font-size:13.2px; max-width:1060px; }}
  .kpi-row {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(195px,1fr)); gap:12px; margin-top:16px; }}
  .kpi {{ background:rgba(255,255,255,0.08); border:1px solid rgba(255,255,255,0.14); border-radius:10px; padding:12px 14px; }}
  .kpi .val {{ font-size:17.5px; font-weight:700; color:#fff; }}
  .kpi .lbl {{ font-size:11.2px; color:#cbd5e1; margin-top:3px; }}
  nav {{ background:#fff; border-bottom:1px solid var(--border); padding:0 32px; display:flex; gap:6px; position:sticky; top:0; z-index:20; overflow-x:auto; }}
  nav button {{ background:none; border:none; border-bottom:3px solid transparent; padding:13px 16px; font-size:13.5px; font-weight:600; color:var(--muted); cursor:pointer; white-space:nowrap; }}
  nav button.active {{ color:var(--accent); border-bottom-color:var(--accent); }}
  main {{ max-width:1380px; margin:20px auto 48px; padding:0 24px; }}
  .tab {{ display:none; }} .tab.active {{ display:block; }}
  .grid-2 {{ display:grid; grid-template-columns:1.0fr 1.22fr; gap:18px; }}
  .grid-2 > .card {{ min-width:0; }}
  @media (max-width:960px) {{ .grid-2 {{ grid-template-columns:1fr; }} }}
  .card {{ background:#fff; border:1px solid var(--border); border-radius:12px; padding:18px 20px; box-shadow:0 1px 3px rgba(15,23,42,0.04); margin-bottom:18px; }}
  .card h2 {{ margin:0 0 6px; font-size:16px; }}
  .card .sub {{ margin:0 0 14px; font-size:12.3px; color:var(--muted); }}
  .controls {{ display:flex; flex-wrap:wrap; gap:10px; align-items:center; margin-bottom:14px; }}
  select, input[type=text] {{ padding:7px 11px; border:1px solid #cbd5e1; border-radius:7px; font-size:13px; background:#fff; }}
  .btn {{ padding:7px 13px; border:1px solid #cbd5e1; border-radius:7px; background:#0f172a; color:#fff; font-size:12.5px; font-weight:600; cursor:pointer; }}
  table {{ width:100%; border-collapse:collapse; font-size:11.9px; }}
  th, td {{ padding:6.5px 7.5px; border-bottom:1px solid var(--border); text-align:left; vertical-align:top; }}
  th {{ background:#f1f5f9; font-weight:600; color:#334155; position:sticky; top:0; }}
  .badge {{ display:inline-block; padding:2px 7px; border-radius:999px; font-size:10.6px; font-weight:600; white-space:nowrap; }}
  .b-good {{ background:#d1fae5; color:#065f46; }}
  .b-alt  {{ background:#dbeafe; color:#1e40af; }}
  .b-warn {{ background:#fef3c7; color:#92400e; }}
  .b-bad  {{ background:#fee2e2; color:#991b1b; }}
  .table-wrap {{ max-height:490px; overflow:auto; border:1px solid var(--border); border-radius:8px; }}
  svg.chart {{ width:100%; height:auto; display:block; }}
  .tooltip {{ position:fixed; pointer-events:none; background:#0f172a; color:#fff; padding:9px 12px; border-radius:8px; font-size:12px; box-shadow:0 6px 20px rgba(0,0,0,0.25); opacity:0; transition:opacity .12s; z-index:99; max-width:360px; line-height:1.4; }}
  .paradox-grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(370px,1fr)); gap:14px; }}
  .p-card {{ border:1px solid var(--border); border-left:4px solid var(--accent); border-radius:10px; padding:14px 16px; background:#fff; }}
  .p-card h3 {{ margin:0 0 6px; font-size:14.5px; }}
  .p-card .row {{ font-size:12.3px; margin:4px 0; }}
  .p-card .lbl {{ font-weight:600; color:#334155; }}
</style>
</head>
<body>
<header>
  <h1>A pan-cancer dual-reference framework and interactive atlas for matching mouse tumour models to human molecular subtypes across six cancers</h1>
  <p>Offline atlas for Supporting Data (Tables S1&ndash;S14): six cancers, {len(two_axis)} subtypes, {n_holdout} held-out patients and <strong>{n_core_profiles} core mouse profiles</strong> ({n_core_cohorts} cohorts, {n_core_groups} groups). It also includes {n_therapy} GSE304115 profiles and external cohorts.</p>
  <div class="kpi-row">
    <div class="kpi"><div class="val">{two_axis["cancer"].nunique()} Cancers / {len(two_axis)} Subtypes</div><div class="lbl">Holdout median AUROC {auroc_rng[0]:.2f}&ndash;{auroc_rng[1]:.2f} (HCC iC2 vs iC3 AUC {ic23_auc}). All-orthologue centroids: raw vs competitor-margin AUROC in LUAD {all_centroids.loc["LUAD","raw_auc"]:.3f} vs {all_centroids.loc["LUAD","margin_auc"]:.3f}; in PRAD {all_centroids.loc["PRAD","raw_auc"]:.3f} vs {all_centroids.loc["PRAD","margin_auc"]:.3f} (Tables S9e,f).</div></div>
    <div class="kpi"><div class="val">{n_core_profiles} Core ({n_core_groups} Groups)</div><div class="lbl">+ {n_therapy} GSE304115 therapy ({n_core_profiles + n_therapy:,} classified profiles)</div></div>
    <div class="kpi"><div class="val">HCC iC2 vs liver</div><div class="lbl">{int(ic2m["groups_reaching_patient_q25"])}/{int(ic2m["n_groups"])} groups reach patient Q25 ({loo_text}). Compared with matched liver: {int(ic2m["below_reference"])} lower, {int(ic2m["equal_reference"])} equal, {int(ic2m["above_reference"])} higher (GSE67790; tumour dissection not reported). Public studies only: {int(pub2["groups_reaching_patient_q25"])}/{int(pub2["n_groups"])} reach Q25; {int(pub2["below_reference"])} lower, {int(pub2["equal_reference"])} equal, {int(pub2["above_reference"])} higher (GSE67790)</div></div>
    <div class="kpi"><div class="val">Length-Norm. Bulk TME</div><div class="lbl">Both species length-normalised, excluding the sorted group: {tme_text}. {tme_versions}</div></div>
    <div class="kpi"><div class="val">External PDAC Lineage</div><div class="lbl">GSE271004 Ductal Basal-like = {g271_d['basal_med']} ({g271_d['basal_first']}/{g271_d['n']} first)</div></div>
  </div>
</header>
<nav>
  <button class="active" onclick="showTab('tab-twoaxis', this)">1. Top Models &amp; References</button>
  <button onclick="showTab('tab-finder', this)">2. Model Finder ({n_core_groups} Groups)</button>
  <button onclick="showTab('tab-paradox', this)">3. Drivers &amp; External PDAC Cohorts</button>
  <button onclick="showTab('tab-tme', this)">4. Bulk Programmes (Incl./Excl. FACS) &amp; GSE304115</button>
  <button onclick="showTab('tab-scorer', this)" style="color:#0f766e;">5. Score New Data (Web Tool)</button>
</nav>
<main>
  <section id="tab-twoaxis" class="tab active">
    <div class="grid-2">
      <div class="card">
        <h2>Mouse Tumour&ndash;Normal Difference and Patient Percentile</h2>
        <p class="sub">Primary normal references ([W] within-study [{n_within}/{len(two_axis)}], [X] cross-study [{n_cross}/{len(two_axis)}]). Diamonds mark the {n_low} subtypes that are less than 20 points above normal tissue in TCGA patients. We describe {n_diff} of them as differentiated; the other is {other_low}. HCC patients and normal livers are scored with the STAR counts used for training. Table S1f gives results for other patient sets and for HCC with RSEM. LUAD:TRU (FACS-sorted): {tru_text}.</p>
        <div class="controls">
          <label style="font-size:12.5px;font-weight:600;">Filter cancer:</label>
          <select id="ta-cancer" onchange="renderTwoAxis()">
            <option value="ALL">All 6 Cancers (19 subtypes)</option>
            <option value="HCC">HCC</option><option value="CRC">CRC</option><option value="BRCA">BRCA</option>
            <option value="PAAD">PAAD</option><option value="LUAD">LUAD</option><option value="PRAD">PRAD</option>
          </select>
        </div>
        <svg id="svg-twoaxis" class="chart" viewBox="0 0 640 420"></svg>
      </div>
      <div class="card">
        <h2>Top Primary Mouse Group per Subtype (Strict vs Tied Top-1 &amp; Prep)</h2>
        <p class="sub">Distinguishes strict unique #1 bootstrap frequency from tied-or-#1 frequency (e.g. HCC iC2 DEN+CCl4: {den_tie["boot_strict_top1_pct"]:.1f}% strict #1 vs {den_tie["boot_tied_or_top1_pct"]:.1f}% tied-or-#1). All ties &amp; leave-cohort-out alternatives in Table S1c.</p>
        <p class="sub">{unit_note}</p>
        <div class="table-wrap">
          <table id="tbl-twoaxis">
            <thead><tr><th>Cancer</th><th>Subtype</th><th>Rep. Model (n)</th><th>Score</th><th>Primary N</th><th>&Delta;(T&minus;N)</th><th>ECDF%</th><th>Strict / Tied #1</th><th>Flags</th></tr></thead>
            <tbody></tbody>
          </table>
        </div>
      </div>
    </div>
    <div class="card">
      <h2>Effect of the Liver Reference on HCC Rankings (Table S6c)</h2>
      <p class="sub">{paired_note}</p>
      <p class="sub">Selected groups. Ranks are among all {int(ic1m["n_groups"])} groups with same-study liver; {int(ic2c["n_groups"])} of them also have a compiled reference. On iC1, tumour score and gain over matched liver were correlated (Spearman &rho; = {float(ic1m["spearman_score_vs_gain"]):.2f}), but {int(ic1m["discordant_pairs"])} of {int(ic1m["total_pairs"])} model pairs changed order. {int(ic1m["meeting_both_criteria"])} groups meet both iC1 criteria ({n_public_both1} from public studies). With RSEM patient scores instead of STAR counts, {int(both_rsem["n_meeting"])} do; resampling the {int(both_star["n_patients"])} STAR-scored patients gives a 95% interval of {int(both_star["boot_n_lo"])}&ndash;{int(both_star["boot_n_hi"])} groups (Table S6j). No group reaches patient Q25 for iC1, and {int(ic3m["groups_reaching_patient_q25"])} reaches it for iC3. The matched references, and {int(ic1m["n_groups"]) - int(ic2c["n_groups"])} of the groups, were added after the initial analysis (Table S6i).</p>
      <table>
        <thead><tr><th>Subtype</th><th>Cohort</th><th>Model</th><th>n</th><th>Tumour</th><th>Compiled liver</th><th>Gain</th><th>Matched liver</th><th>Median</th><th>Gain</th><th>Rank: score</th><th>Rank: matched gain</th><th>Note</th></tr></thead>
        <tbody id="tbl-swaps"></tbody>
      </table>
    </div>
  </section>

  <section id="tab-finder" class="tab">
    <div class="card">
      <h2>Interactive Core Model Finder ({n_core_profiles} Expression Profiles, {n_core_groups} Exact 5-Tuple Groups)</h2>
      <p class="sub">The default view shows eligible primary tumour groups. Eligible rank uses the complete candidate pool for each cancer and subtype. Ties share a rank, and searching preserves it. Scores use the deposited expression units.</p>
      <div class="controls">
        <select id="mf-cancer" onchange="populateSubtypes(); renderModelTable();"></select>
        <select id="mf-subtype" onchange="renderModelTable();"></select>
        <select id="mf-scope" aria-label="Candidate eligibility" onchange="renderModelTable()"><option value="eligible" selected>Eligible candidates</option><option value="all">All tissues, lesions and controls</option></select>
        <input type="text" id="mf-search" placeholder="Filter model, cohort (GSE...), site, condition..." oninput="renderModelTable()">
        <button class="btn" onclick="exportCSV()">Export Filtered CSV</button>
      </div>
      <div class="table-wrap">
        <table id="tbl-models">
          <thead><tr><th>Eligible rank</th><th>Eligibility</th><th>Cancer</th><th>Subtype</th><th>Model</th><th>Condition</th><th>Cohort</th><th>Site</th><th>n</th><th>Score</th><th>Input units</th><th>Human Med.</th><th>vs Matched Same-study Liver</th><th>Note</th></tr></thead>
          <tbody></tbody>
        </table>
      </div>
    </div>
  </section>

  <section id="tab-paradox" class="tab">
    <div class="card">
      <h2>External PDAC Cohorts by Cell of Origin (Tables S13, S13b)</h2>
      <p class="sub">Deposited counts; 20 of 20 pairs measured. Acinar-origin tumours had higher Classical scores in both cohorts (exact P = {pdac_t.loc["GSE164180","exact_p"]:.3f} and {pdac_t.loc["GSE271004","exact_p"]:.2f}; post hoc stratified P = {pdac_t.loc["Both, stratified by cohort","exact_p"]:.3f}), but {g271_a["basal_first"]} of {g271_a["n"]} acinar-origin GSE271004 tumours still scored highest on Basal-like. Classical and Basal-like scores sum to 100.</p>
      <table>
        <thead><tr><th>Cohort</th><th>Cell of Origin</th><th>n (Primary Bulk)</th><th>Pairs</th><th>Basal-like Med.</th><th>Classical Med.</th><th>Basal-like First</th><th>Classical First</th></tr></thead>
        <tbody id="tbl-pdac-ext"></tbody>
      </table>
    </div>
    <div class="card">
      <h2>Driver and Subtype Examples</h2>
      <p class="sub">Selected examples. They do not estimate how often a driver fails to predict the subtype.</p>
      <div class="paradox-grid" id="paradox-cards"></div>
    </div>
    <div class="card">
      <h2>TCGA Marginal Driver Alteration Frequencies (%) by Subtype</h2>
      <p class="sub">Patients with a subtype label and the data needed to detect the alteration. Hover over a cell for the numbers and the definition. Some LUAD values include deep deletions. PRAD PTEN and RB1 loss includes single-copy loss, and MYC gain includes low-level gain.</p>
      <div class="controls">
        <select id="drv-cancer" onchange="renderDrivers()">
          <option value="HCC">{drv_label["HCC"]}</option><option value="CRC">{drv_label["CRC"]}</option>
          <option value="BRCA">{drv_label["BRCA"]}</option><option value="PAAD">{drv_label["PAAD"]}</option>
          <option value="LUAD">{drv_label["LUAD"]}</option><option value="PRAD">{drv_label["PRAD"]}</option>
        </select>
      </div>
      <div class="table-wrap"><table id="tbl-drivers"></table></div>
    </div>
  </section>

  <section id="tab-tme" class="tab">
    <div class="grid-2">
      <div class="card">
        <h2>Six-Cancer Bulk Microenvironmental Audit (All 19 &amp; Excl. FACS 18 Pairs)</h2>
        <p class="sub">Excluding FACS-sorted GSE84447 LUAD:TRU leaves 18 pairs across all 6 cancers with these cancer-level directions and exact Wilcoxon P values after length normalisation of both species: {tme_text}. {tme_versions}</p>
        <div class="table-wrap">
          <table id="tbl-tme">
            <thead><tr><th>Programme (Genes)</th><th>Orig &Delta;</th><th>Len.-Norm &Delta;</th><th>Excl. FACS &Delta; (18)</th><th>Cancers &lt;0 (Excl. FACS)</th><th>Wilcoxon P (n=6)</th><th>Dedup LME P (n=17)</th></tr></thead>
            <tbody></tbody>
          </table>
        </div>
      </div>
      <div class="card">
        <h2>Exploratory GSE304115 Therapy Reanalysis (309 Profiles; 16 / 12 Models)</h2>
        <p class="sub">Model-level reanalysis (raw counts) distinguishing baseline predictors, on-treatment pharmacodynamic readouts and paired shifts. Grey diamonds mark the 4 models not tested on dual-ICB.</p>
        <div class="controls">
          <select id="th-arm" onchange="renderTherapy()">
            <option value="Carboplatin + Paclitaxel">Carboplatin + Paclitaxel (n={n_trt["Carboplatin + Paclitaxel"]}; base CD8 vs &Delta;OS &rho;={half_up(chemo["effect"], 2)}, q144={kv(chemo)["q144"]}, q180={chemo["adj_q"]:.4f})</option>
            <option value="Trametinib">Trametinib (n={n_trt["Trametinib"]}; on-trt abs. CC vs &Delta;OS &rho;={half_up(tram["effect"], 2)}, q144={kv(tram)["q144"]}; paired LumA shift q180={tshift["adj_q"]:.4f})</option>
            <option value="anti-PD1 + anti-CTLA4">anti-PD1 + anti-CTLA4 (n={n_trt["anti-PD1 + anti-CTLA4"]}; E0771 {signed(e0771_icb, 0)}d outlier)</option>
            <option value="Erlotinib">Erlotinib (n={n_trt["Erlotinib"]})</option>
          </select>
        </div>
        <svg id="svg-therapy" class="chart" viewBox="0 0 560 320"></svg>
      </div>
    </div>
  </section>

  <section id="tab-scorer" class="tab">
    <div class="card" style="border-left:4px solid #0d9488;">
      <h2>Zero-Install Gene-Order Subtype Scorer &amp; Dual-Reference Calibrator</h2>
      <p class="sub"><strong>100% browser-local execution:</strong> your expression matrix is scored in memory and never uploaded to any server. Accepts raw RNA-seq counts, TPM, FPKM, log2-CPM or microarray intensities (genes &times; samples CSV or TSV, first column = gene symbol) with either <strong>Mouse gene symbols</strong> (e.g. <em>Kras</em>, <em>Glul</em>, <em>Mki67</em>; mapped via bundled 1:1 Ensembl orthologues) or <strong>Human symbols</strong>. Implements the exact tie-consistent half-vote rule of <code>score_gene_order_panel()</code>.</p>
      <div class="controls">
        <label style="font-size:12.5px;font-weight:600;">1. Select locked panel:</label>
        <select id="sc-panel" onchange="runWebScorer()"></select>
        <label class="btn" style="background:#0f766e;border-color:#0f766e;">
          2. Upload CSV / TSV Matrix
          <input type="file" id="sc-file" accept=".csv,.tsv,.txt" style="display:none" onchange="handleScorerFile(event)">
        </label>
        <button class="btn" style="background:#1e40af;border-color:#1e40af;" onclick="loadBundledDemo()">Load GSE84447 LUAD Demo (10 Tumours + 2 Normals)</button>
        <button class="btn" style="background:#fff;color:#0f172a;" onclick="downloadTemplateCSV()">Download Template CSV</button>
        <button class="btn" id="sc-export-btn" style="display:none;" onclick="exportScoredCSV()">Export Scored Samples (.csv)</button>
      </div>
      <details style="margin-bottom:12px;">
        <summary style="font-size:12.5px;font-weight:600;color:#334155;cursor:pointer;">Or paste CSV / TSV expression matrix directly</summary>
        <textarea id="sc-paste" rows="6" style="width:100%;margin-top:8px;font-family:monospace;font-size:11.5px;padding:8px;border:1px solid #cbd5e1;border-radius:8px;" placeholder="gene,Normal_1,Normal_2,Tumour_1,Tumour_2,Tumour_3&#10;Mki67,1.2,1.5,24.8,31.0,28.4&#10;..."></textarea>
        <div style="margin-top:6px;"><button class="btn" onclick="scoreFromTextarea()">Score Pasted Matrix</button></div>
      </details>
      <div id="sc-sample-roles" style="display:none;background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;padding:10px 12px;margin-bottom:12px;">
        <div style="font-size:12.2px;font-weight:600;color:#334155;margin-bottom:6px;">3. Assign Same-Study Normal Control Samples <span style="font-weight:400;color:#64748b;">(check any non-tumour tissue columns to compute within-study [W] gain; leave unchecked to use the built-in atlas organ normal reference [X]):</span></div>
        <div id="sc-role-boxes" style="display:flex;flex-wrap:wrap;gap:8px;max-height:110px;overflow:auto;"></div>
      </div>
      <div id="sc-status" style="font-size:12.5px;color:#475569;">Click <strong>Load GSE84447 LUAD Demo</strong> or upload a CSV/TSV expression matrix to compute subtype scores, pair-coverage QC and dual-reference calibration.</div>
    </div>

    <div id="sc-results-wrap" style="display:none;">
      <div class="grid-2">
        <div class="card">
          <h2>Your Cohort on the Two-Axis Calibration Map</h2>
          <p class="sub">Gold stars (&#9733;) mark your uploaded tumour group median for each subtype in the selected panel alongside the 19 six-cancer atlas benchmark leaders. Shaded green zone marks &Delta;(T&minus;N) &ge; +20 and distance to patient median &ge; &minus;20.</p>
          <svg id="svg-scorer-quad" class="chart" viewBox="0 0 600 390"></svg>
        </div>
        <div class="card">
          <h2>Group Dual-Reference Calibration Summary</h2>
          <p class="sub" id="sc-group-sub"></p>
          <div class="table-wrap">
            <table id="tbl-scorer-group">
              <thead><tr><th>Subtype</th><th>Tumour Med. (n)</th><th>Normal Ref.</th><th>&Delta;(T&minus;N)</th><th>Patient Med.</th><th>Vs. Patient Med.</th><th>Patient Q25</th><th>Dual-Reference Verdict</th></tr></thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </div>
      <div class="card">
        <h2>Per-Sample Subtype Scores &amp; Pair-Coverage Quality Control</h2>
        <p class="sub">Matches <code>score_gene_order_panel()</code> in <code>R/gene_order_benchmark.R</code>: a gene pair is usable only if both orthologues are non-missing; if any pairwise contrast has zero usable pairs, affected scores return <code>NA</code> (<code>missing_contrast</code>) rather than averaging over incomplete contrasts.</p>
        <div class="table-wrap"><table id="tbl-scorer-samples"></table></div>
      </div>
    </div>
  </section>

</main>
<div id="tooltip" class="tooltip"></div>
<script>
const DATA = {json.dumps(payload, allow_nan=False)};
const PAL = {{HCC:"#E64B35", CRC:"#4DBBD5", BRCA:"#00A087", PAAD:"#3C5488", LUAD:"#F39B7F", PRAD:"#8491B4"}};
const tt = document.getElementById("tooltip");
function showTT(e, html) {{ tt.innerHTML = html; tt.style.opacity = 1; tt.style.left = Math.min(window.innerWidth-370, e.clientX+14)+"px"; tt.style.top = Math.min(window.innerHeight-170, e.clientY+14)+"px"; }}
function hideTT() {{ tt.style.opacity = 0; }}
function showTab(id, btn) {{ document.querySelectorAll(".tab").forEach(t=>t.classList.remove("active")); document.querySelectorAll("nav button").forEach(b=>b.classList.remove("active")); document.getElementById(id).classList.add("active"); btn.classList.add("active"); }}

function renderTwoAxis() {{
  const filt = document.getElementById("ta-cancer").value;
  const rows = filt === "ALL" ? DATA.two_axis : DATA.two_axis.filter(r => r.cancer === filt);
  const svg = document.getElementById("svg-twoaxis");
  const W=640, H=420, ml=58, mr=22, mt=20, mb=48, xMin=-48, xMax=48, yMin=-3, yMax=66;
  const sx = x => ml + (x-xMin)/(xMax-xMin)*(W-ml-mr);
  const sy = y => H - mb - (y-yMin)/(yMax-yMin)*(H-mt-mb);
  let s = `<rect x="${{sx(20)}}" y="${{sy(66)}}" width="${{sx(48)-sx(20)}}" height="${{sy(20)-sy(66)}}" fill="#dcfce7" opacity="0.6"/>`;
  [-40,-20,0,20,40].forEach(x => {{
    s += `<line x1="${{sx(x)}}" y1="${{mt}}" x2="${{sx(x)}}" y2="${{H-mb}}" stroke="${{x===20?'#15803d':'#e2e8f0'}}" stroke-dasharray="${{x===20?'5,3':(x===0?'2,2':'')}}"/>`;
    s += `<text x="${{sx(x)}}" y="${{H-mb+16}}" text-anchor="middle" font-size="11" fill="#475569">${{x}}</text>`;
  }});
  [0,20,25,40,60].forEach(y => {{
    s += `<line x1="${{ml}}" y1="${{sy(y)}}" x2="${{W-mr}}" y2="${{sy(y)}}" stroke="${{y===25?'#1e40af':'#e2e8f0'}}" stroke-dasharray="${{y===25?'4,3':''}}"/>`;
    if (y !== 25) s += `<text x="${{ml-8}}" y="${{sy(y)+4}}" text-anchor="end" font-size="11" fill="#475569">${{y}}</text>`;
  }});
  s += `<text x="${{ml+4}}" y="${{sy(25)-4}}" font-size="10" font-style="italic" fill="#1e40af">Human Q25 (25th pct)</text>`;
  s += `<line x1="${{ml}}" y1="${{H-mb}}" x2="${{W-mr}}" y2="${{H-mb}}" stroke="#334155" stroke-width="1.4"/><line x1="${{ml}}" y1="${{mt}}" x2="${{ml}}" y2="${{H-mb}}" stroke="#334155" stroke-width="1.4"/>`;
  s += `<text x="${{(ml+W-mr)/2}}" y="${{H-10}}" text-anchor="middle" font-size="12" font-weight="600">Mouse tumour &minus; normal score difference (primary ref, pts)</text>`;
  s += `<text transform="rotate(-90 16 ${{(mt+H-mb)/2}})" x="16" y="${{(mt+H-mb)/2}}" text-anchor="middle" font-size="12" font-weight="600">Mouse position in held-out human subtype (ECDF %)</text>`;
  rows.forEach((r, idx) => {{
    const cx=sx(r.primary_specificity), cy=sy(r.mouse_ecdf_holdout_pct), col=PAL[r.cancer]||"#334155";
    const xlo=sx(r.primary_spec_ci_lo), xhi=sx(r.primary_spec_ci_hi);
    s += `<line x1="${{xlo}}" y1="${{cy}}" x2="${{xhi}}" y2="${{cy}}" stroke="${{col}}" stroke-width="1.4" opacity="0.6"/>`;
    if (r.human_passes_20) {{
      s += `<circle cx="${{cx}}" cy="${{cy}}" r="6.2" fill="${{col}}" stroke="#0f172a" stroke-width="1.2" style="cursor:pointer" data-idx="${{idx}}" class="ta-pt"/>`;
    }} else {{
      s += `<polygon points="${{cx}},${{cy-7}} ${{cx+7}},${{cy}} ${{cx}},${{cy+7}} ${{cx-7}},${{cy}}" fill="${{col}}" stroke="#0f172a" stroke-width="1.2" style="cursor:pointer" data-idx="${{idx}}" class="ta-pt"/>`;
    }}
    s += `<text x="${{cx+8}}" y="${{cy+3.5}}" font-size="9.8" font-weight="600" fill="#1e293b">${{r.cancer}}:${{r.subtype}}</text>`;
  }});
  svg.innerHTML = s;
  svg.querySelectorAll(".ta-pt").forEach(el => {{
    const r = rows[+el.dataset.idx];
    const tag = r.normal_ref_type === "within_study" ? "[W] within-study" : "[X] cross-study";
    el.addEventListener("mousemove", e => showTT(e,
      `<strong>${{r.cancer}} : ${{r.subtype}}</strong><br>Rep. model: ${{r.model}} (${{r.cohort}}, n=${{r.samples}}; ${{r.sample_prep}})<br>`+
      `Tumour median: ${{r.score}} | Primary N (${{tag}}, n=${{r.normal_n_used}}): ${{r.primary_normal_score}}<br>`+
      `Primary &Delta;(T&minus;N): <strong>${{r.primary_specificity>0?'+':''}}${{r.primary_specificity}}</strong> [fixed-N CI ${{r.primary_spec_ci_lo}} to ${{r.primary_spec_ci_hi}}]<br>`+
      `Pooled cross-study &Delta;: ${{r.cross_study_specificity>0?'+':''}}${{r.cross_study_specificity}} (N=${{r.cross_study_normal_score}})<br>`+
      `Bootstrap strict #1: <strong>${{r.strict_top1_pct}}%</strong> | tied-or-#1: ${{r.tied_top1_pct}}%<br>`+
      `Human ECDF: ${{r.mouse_ecdf_holdout_pct}}% | Human TCGA &Delta;: ${{r.human_delta_TN>0?'+':''}}${{r.human_delta_TN}}`+
      (r.n_tied_top_groups > 1 ? `<br><span style="color:#fde68a">Tied top (${{r.n_tied_top_groups}}): ${{r.tied_top_models}}</span>` : '')
    ));
    el.addEventListener("mouseleave", hideTT);
  }});
  const tb = document.querySelector("#tbl-twoaxis tbody");
  tb.innerHTML = rows.map(r => {{
    const refTag = r.normal_ref_type === "within_study" ? "<span class='badge b-good'>W</span>" : "<span class='badge b-alt'>X</span>";
    let flags = "";
    if (r.sample_prep.includes("FACS")) flags += "<span class='badge b-bad'>FACS</span> ";
    if (!r.human_passes_20) flags += "<span class='badge b-warn'>Human &Delta;&lt;+20</span> ";
    if (r.n_tied_top_groups > 1) flags += `<span class='badge b-alt'>${{r.n_tied_top_groups}} ties</span> `;
    if (r.cancer === "HCC" && (r.subtype === "iC2" || r.subtype === "iC3")) flags += `<span class='badge b-bad'>AUC ${{DATA.ic23_auc}}</span>`;
    return `<tr><td><span class="badge" style="background:${{PAL[r.cancer]}};color:#fff">${{r.cancer}}</span></td><td><strong>${{r.subtype}}</strong></td><td>${{r.model}} <span style="color:#64748b">(${{r.cohort}}, n=${{r.samples}})</span></td><td>${{r.score}}</td><td>${{r.primary_normal_score}} ${{refTag}}</td><td><strong>${{r.primary_specificity>0?'+':''}}${{r.primary_specificity}}</strong></td><td>${{r.mouse_ecdf_holdout_pct}}%</td><td><strong>${{r.strict_top1_pct}}%</strong> / ${{r.tied_top1_pct}}%</td><td>${{flags || "<span class='badge b-good'>Unique</span>"}}</td></tr>`;
  }}).join("");
}}

function renderSwaps() {{
  document.getElementById("tbl-swaps").innerHTML = DATA.rank_swaps.map(r => `<tr>
    <td><strong>${{r.subtype}}</strong></td><td>${{r.cohort}}</td><td>${{r.model}}</td><td>${{r.n}}</td>
    <td>${{r.tumour_median}}</td><td>${{r.control_median===null?'&ndash;':r.control_median}}</td><td>${{r.delta===null?'&ndash;':(r.delta>0?'+':'')+r.delta}}</td>
    <td>${{r.matched_group}}</td><td>${{r.matched_median}}</td><td><strong>${{r.delta_m>0?'+':''}}${{r.delta_m}}</strong></td>
    <td>${{r.rk_abs}}</td><td>${{r.rk_m}}</td><td style="font-size:11.2px;color:#475569">${{r.flag}}</td>
  </tr>`).join("");
}}
function renderPdacExt() {{
  document.getElementById("tbl-pdac-ext").innerHTML = DATA.pdac_external.map(r => `<tr>
    <td><strong>${{r.cohort}}</strong></td><td>${{r.lineage}}</td><td>${{r.n}}</td><td>${{r.pairs}}/20</td>
    <td><strong>${{r.basal_med}}</strong></td><td>${{r.classical_med}}</td><td>${{r.basal_first}}/${{r.n}}</td><td>${{r.classical_first}}/${{r.n}}</td>
  </tr>`).join("");
}}

function populateCancers() {{
  const csel = document.getElementById("mf-cancer");
  csel.innerHTML = ["HCC","CRC","BRCA","PAAD","LUAD","PRAD"].map(c => `<option value="${{c}}">${{c}}</option>`).join("");
  populateSubtypes();
}}
function populateSubtypes() {{
  const c = document.getElementById("mf-cancer").value;
  const subs = [...new Set(DATA.models.filter(m => m.cancer === c).map(m => m.subtype))];
  document.getElementById("mf-subtype").innerHTML = subs.map(s => `<option value="${{s}}">${{s}}</option>`).join("");
}}
let filteredModels = [];
function renderModelTable() {{
  const c = document.getElementById("mf-cancer").value;
  const st = document.getElementById("mf-subtype").value;
  const q = document.getElementById("mf-search").value.trim().toLowerCase();
  const all = document.getElementById("mf-scope").value === "all";
  filteredModels = DATA.models.filter(m => m.cancer===c && m.subtype===st && (all || m.eligible) && (!q || `${{m.model}} ${{m.cohort}} ${{m.site}} ${{m.model_type}}`.toLowerCase().includes(q))).sort((a,b)=>Number(b.eligible)-Number(a.eligible) || (a.eligible_rank ?? Infinity)-(b.eligible_rank ?? Infinity) || b.score-a.score || a.cohort.localeCompare(b.cohort) || a.model.localeCompare(b.model));
  const warn = (c === "HCC" && (st === "iC2" || st === "iC3")) ? `<span class='badge b-bad'>Pairwise AUC ${{DATA.ic23_auc}}</span>` : "";
  document.querySelector("#tbl-models tbody").innerHTML = filteredModels.map(m => `<tr>
    <td>${{m.eligible_rank ?? "—"}}</td><td>${{m.eligible ? "Eligible" : m.exclusion_reason}}</td><td>${{m.cancer}}</td><td>${{m.subtype}}</td><td><strong>${{m.model}}</strong></td><td>${{m.model_type}}</td><td>${{m.cohort}}</td><td>${{m.site}}</td><td>${{m.samples}}</td><td><strong>${{m.score}}</strong></td><td>${{m.input_units}}</td><td>${{m.human_median}}</td><td>${{m.cancer!=='HCC' ? '&ndash;' : (m.liver_gain===null ? 'Not compared' : (m.liver_gain>0?'+':'')+m.liver_gain)}}</td><td>${{m.tissue_note ? `<span class='badge b-warn'>${{m.tissue_note}}</span> ` : ""}}${{m.cohort==='GSE84447' && !m.site.includes('Normal') ? "<span class='badge b-warn'>FACS</span> " : ""}}${{warn}}</td>
  </tr>`).join("");
}}
function exportCSV() {{
  const hdr = ["cancer","subtype","cohort","model","model_type","site","samples","eligible","eligible_rank","exclusion_reason","input_units","score_units","score","human_median","liver_gain","tissue_note"];
  const lines = [hdr.join(",")].concat(filteredModels.map(m => hdr.map(k => `"${{String(m[k]===null?"":m[k]).replace(/"/g,'""')}}"`).join(",")));
  const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([lines.join("\\n")], {{type:"text/csv"}}));
  a.download = `mouse_models_${{document.getElementById("mf-cancer").value}}_${{document.getElementById("mf-subtype").value}}.csv`; a.click();
}}
function renderParadoxes() {{
  document.getElementById("paradox-cards").innerHTML = DATA.paradoxes.map(p => `<div class="p-card" style="border-left-color:${{PAL[p.cancer]}}">
    <h3>${{p.cancer}} &mdash; ${{p.subtype}}</h3>
    <div class="row"><span class="lbl">Human TCGA drivers:</span> ${{p.human_driver}}</div>
    <div class="row"><span class="lbl">Expected / contrast:</span> ${{p.mouse_expected}}</div>
    <div class="row"><span class="lbl">Observed in mice:</span> ${{p.mouse_actual}}</div>
    <div class="row"><span class="lbl">Interpretation:</span> ${{p.mechanism}}</div>
  </div>`).join("");
}}
function renderDrivers() {{
  const c = document.getElementById("drv-cancer").value;
  const rows = DATA.drivers.filter(d => d.cancer === c);
  const subs = [...new Set(rows.map(d => d.subtype))];
  const genes = [...new Set(rows.map(d => d.gene))];
  let h = `<thead><tr><th>Driver Gene</th>${{subs.map(s=>`<th>${{s}}</th>`).join("")}}</tr></thead><tbody>`;
  genes.forEach(g => {{
    h += `<tr><td><strong>${{g.replace(/_/g,' ')}}</strong></td>`;
    subs.forEach(s => {{
      const hit = rows.find(d => d.gene===g && d.subtype===s);
      const v = hit ? hit.alt_pct : 0;
      const tip = hit ? `${{hit.n_altered}}/${{hit.n_patients}}: ${{hit.alt_definition}}` : "";
      h += `<td title="${{tip}}" style="background:rgba(230,75,53,${{Math.min(0.85,v/95)}});color:${{v>=45?'#fff':'#0f172a'}};font-weight:600">${{v.toFixed(1)}}%</td>`;
    }});
    h += `</tr>`;
  }});
  document.getElementById("tbl-drivers").innerHTML = h + "</tbody>";
}}
function renderTME() {{
  const names = DATA.tme_names;
  document.querySelector("#tbl-tme tbody").innerHTML = DATA.tme_stats.map(r => `<tr>
    <td><strong>${{names[r.tme_program] || r.tme_program}}</strong></td>
    <td>${{r.median_delta_orig>0?'+':''}}${{r.median_delta_orig}}</td>
    <td><strong style="color:${{r.median_delta_tpm<-5?'#b91c1c':'#065f46'}}">${{r.median_delta_tpm>0?'+':''}}${{r.median_delta_tpm}}</strong></td>
    <td><strong style="color:${{r.median_delta_tpm_noFACS<-5?'#b91c1c':'#065f46'}}">${{r.median_delta_tpm_noFACS>0?'+':''}}${{r.median_delta_tpm_noFACS}}</strong></td>
    <td>${{r.cancers_neg_tpm_noFACS}}/6</td>
    <td>${{Number(r.cancer6_wilcox_p_tpm_noFACS).toFixed(4)}}</td>
    <td>${{Number(r.lme_dedup_p_tpm)<0.001?Number(r.lme_dedup_p_tpm).toExponential(1):Number(r.lme_dedup_p_tpm).toFixed(4)}}</td>
  </tr>`).join("");
}}
function renderTherapy() {{
  const arm = document.getElementById("th-arm").value;
  const rows = DATA.therapy.filter(r => r.treatment === arm);
  const useX = arm === "Trametinib" ? "ontrt_cc" : "base_cd8";
  const xLbl = arm === "Trametinib" ? "On-treatment Cell Cycle score (pharmacodynamic)" : "Baseline mouse CD8-related score";
  const xs = rows.map(r=>r[useX]), ys = rows.map(r=>r.delta_os);
  const xMin=Math.min(...xs)-4, xMax=Math.max(...xs)+4, yMin=Math.min(-10,Math.min(...ys)-6), yMax=Math.max(...ys)+8;
  const W=560, H=320, ml=54, mr=22, mt=18, mb=44;
  const sx = x => ml + (x-xMin)/(xMax-xMin)*(W-ml-mr);
  const sy = y => H - mb - (y-yMin)/(yMax-yMin)*(H-mt-mb);
  let s = `<line x1="${{ml}}" y1="${{sy(0)}}" x2="${{W-mr}}" y2="${{sy(0)}}" stroke="#94a3b8" stroke-dasharray="4,3"/>`;
  s += `<line x1="${{ml}}" y1="${{H-mb}}" x2="${{W-mr}}" y2="${{H-mb}}" stroke="#334155"/><line x1="${{ml}}" y1="${{mt}}" x2="${{ml}}" y2="${{H-mb}}" stroke="#334155"/>`;
  s += `<text x="${{(ml+W-mr)/2}}" y="${{H-10}}" text-anchor="middle" font-size="11.5" font-weight="600">${{xLbl}}</text>`;
  s += `<text transform="rotate(-90 16 ${{(mt+H-mb)/2}})" x="16" y="${{(mt+H-mb)/2}}" text-anchor="middle" font-size="11.5" font-weight="600">${{arm}} &Delta;OS (days)</text>`;
  rows.forEach((r, idx) => {{
    const cx=sx(r[useX]), cy=sy(r.delta_os);
    const untestedIcb = (arm === "Carboplatin + Paclitaxel" && r.icb_delta === null);
    if (untestedIcb) {{
      s += `<polygon points="${{cx}},${{cy-6.5}} ${{cx+6.5}},${{cy}} ${{cx}},${{cy+6.5}} ${{cx-6.5}},${{cy}}" fill="#d1d5db" stroke="#334155" stroke-width="1.3" style="cursor:pointer" data-idx="${{idx}}" class="th-pt"/>`;
    }} else {{
      const col = arm==="Trametinib" ? "#00A087" : (r.model==="E0771" ? "#E64B35" : "#3C5488");
      s += `<circle cx="${{cx}}" cy="${{cy}}" r="6" fill="${{col}}" stroke="#fff" stroke-width="1.3" style="cursor:pointer" data-idx="${{idx}}" class="th-pt"/>`;
    }}
    if (["E0771","MMTV-Neu","KPB1-A","KPB1-B","C3-TAG","2208","2153","T11-APOBEC"].includes(r.model))
      s += `<text x="${{cx+7}}" y="${{cy+3}}" font-size="9.5" fill="#1e293b">${{r.model}}</text>`;
  }});
  const svg = document.getElementById("svg-therapy");
  svg.innerHTML = s;
  svg.querySelectorAll(".th-pt").forEach(el => {{
    const r = rows[+el.dataset.idx];
    const icbTxt = r.icb_delta === null ? "Not tested" : `${{r.icb_delta>0?'+':''}}${{r.icb_delta}} d`;
    el.addEventListener("mousemove", e => showTT(e, `<strong>${{r.model}}</strong> (${{arm}})<br>&Delta;OS: <strong>${{r.delta_os>0?'+':''}}${{r.delta_os}} d</strong> (Unt: ${{r.unt_os}}d &rarr; Trt: ${{r.trt_os}}d)<br>Baseline CD8: ${{r.base_cd8}} | Dual-ICB &Delta;OS: ${{icbTxt}}<br>On-trt Cell Cycle: ${{r.ontrt_cc}} (paired &Delta;CC: ${{r.delta_cc>0?'+':''}}${{r.delta_cc}}, &Delta;LumA: ${{r.delta_luma>0?'+':''}}${{r.delta_luma}})`));
    el.addEventListener("mouseleave", hideTT);
  }});
}}


let scorerMatrix = null; // {{samples:[], expr:{{HUMAN_SYM: Float64Array}}}}
let lastScoredRows = [];

function populateScorerPanels() {{
  const sel = document.getElementById("sc-panel");
  sel.innerHTML = Object.entries(DATA.web_panels).map(([k, v]) => `<option value="${{k}}" ${{k==="LUAD"?"selected":""}}>${{v.label}}</option>`).join("");
}}

function medianOf(arr) {{
  const v = arr.filter(x => x !== null && !Number.isNaN(x)).slice().sort((a,b)=>a-b);
  if (!v.length) return null;
  const m = Math.floor(v.length / 2);
  return v.length % 2 ? v[m] : 0.5 * (v[m - 1] + v[m]);
}}

function parseDelimitedMatrix(text) {{
  const lines = text.replace(/\\r\\n/g, "\\n").replace(/\\r/g, "\\n").split("\\n").filter(l => l.trim().length > 0 && !l.trim().startsWith("#"));
  if (lines.length < 2) throw new Error("Matrix needs a header row and at least one gene row.");
  const delim = (lines[0].split("\\t").length > lines[0].split(",").length) ? "\\t" : ",";
  const splitLine = line => {{
    const out = []; let cur = "", inQ = false;
    for (let i = 0; i < line.length; i++) {{
      const ch = line[i];
      if (ch === '"') {{ inQ = !inQ; continue; }}
      if (ch === delim && !inQ) {{ out.push(cur.trim()); cur = ""; }} else cur += ch;
    }}
    out.push(cur.trim());
    return out;
  }};
  let hdr = splitLine(lines[0]);
  const firstRow = splitLine(lines[1]);
  if (hdr.length === firstRow.length - 1) hdr = ["gene"].concat(hdr); // R write.table style header
  const samples = hdr.slice(1);
  if (!samples.length) throw new Error("No sample columns detected.");
  const sums = {{}}, counts = {{}};
  let rawMatched = 0;
  for (let r = 1; r < lines.length; r++) {{
    const cols = splitLine(lines[r]);
    if (cols.length < samples.length + 1) continue;
    const rawSym = cols[0].trim();
    if (!rawSym) continue;
    const hsym = DATA.orth_lut[rawSym.toLowerCase()];
    if (!hsym) continue;
    rawMatched++;
    if (!sums[hsym]) {{
      sums[hsym] = new Array(samples.length).fill(0);
      counts[hsym] = new Array(samples.length).fill(0);
    }}
    for (let j = 0; j < samples.length; j++) {{
      const val = cols[j + 1] === "" || cols[j + 1] === "NA" ? NaN : Number(cols[j + 1]);
      if (!Number.isNaN(val)) {{
        sums[hsym][j] += val;
        counts[hsym][j] += 1;
      }}
    }}
  }}
  const expr = {{}};
  Object.keys(sums).forEach(h => {{
    expr[h] = sums[h].map((s, j) => counts[h][j] > 0 ? s / counts[h][j] : NaN);
  }});
  return {{ samples, expr, mappedGenes: Object.keys(expr).length, rawMatched }};
}}

function buildRoleCheckboxes(samples) {{
  const boxWrap = document.getElementById("sc-role-boxes");
  const normRe = /(normal|ctrl|control|non[_-]?tumou?r|wt|healthy|paratumou?r|peritumou?r|adjacent)/i;
  boxWrap.innerHTML = samples.map((s, i) => {{
    const chk = normRe.test(s) ? "checked" : "";
    return `<label style="font-size:11.6px;background:#fff;border:1px solid #cbd5e1;border-radius:6px;padding:3px 8px;cursor:pointer;"><input type="checkbox" class="sc-norm-cb" data-idx="${{i}}" ${{chk}} onchange="runWebScorer()"> ${{s}}</label>`;
  }}).join("");
  document.getElementById("sc-sample-roles").style.display = "block";
}}

function loadMatrixText(text, sourceLabel) {{
  try {{
    scorerMatrix = parseDelimitedMatrix(text);
    buildRoleCheckboxes(scorerMatrix.samples);
    document.getElementById("sc-status").innerHTML = `<span class="badge b-good">Loaded</span> <strong>${{sourceLabel}}</strong>: ${{scorerMatrix.samples.length}} samples, ${{scorerMatrix.mappedGenes}} mapped panel orthologues.`;
    runWebScorer();
  }} catch (err) {{
    document.getElementById("sc-status").innerHTML = `<span class="badge b-bad">Error</span> ${{err.message}}`;
  }}
}}

function handleScorerFile(ev) {{
  const file = ev.target.files[0];
  if (!file) return;
  const reader = new FileReader();
  reader.onload = e => loadMatrixText(e.target.result, file.name);
  reader.readAsText(file);
}}

function scoreFromTextarea() {{
  const txt = document.getElementById("sc-paste").value;
  if (!txt.trim()) return;
  loadMatrixText(txt, "Pasted matrix");
}}

function loadBundledDemo() {{
  document.getElementById("sc-panel").value = "LUAD";
  loadMatrixText(DATA.demo_luad_csv, "Bundled GSE84447 LUAD example (10 Kras;Trp53 tumours + 2 normal lungs)");
}}

function downloadTemplateCSV() {{
  const pid = document.getElementById("sc-panel").value;
  const p = DATA.web_panels[pid];
  const genes = [...new Set(p.pairs.flatMap(x => [x.gene_a, x.gene_b]))];
  const lines = ["gene,Normal_Control_1,Normal_Control_2,Mouse_Tumour_1,Mouse_Tumour_2,Mouse_Tumour_3"]
    .concat(genes.map((g, i) => `${{g}},${{(10 + (i%7)*3)}},${{(11 + (i%7)*3)}},${{(15 + ((i*5)%19)*4)}},${{(14 + ((i*5)%19)*4)}},${{(16 + ((i*5)%19)*4)}}`));
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([lines.join("\\n")], {{type:"text/csv"}}));
  a.download = `template_${{pid}}_expression.csv`;
  a.click();
}}

function runWebScorer() {{
  if (!scorerMatrix) return;
  const pid = document.getElementById("sc-panel").value;
  const panel = DATA.web_panels[pid];
  const classes = panel.classes;
  const contrasts = [];
  const seenC = new Set();
  panel.pairs.forEach(pr => {{
    const key = pr.class_a + "||" + pr.class_b;
    if (!seenC.has(key)) {{ seenC.add(key); contrasts.push([pr.class_a, pr.class_b]); }}
  }});

  const normIdx = new Set([...document.querySelectorAll(".sc-norm-cb:checked")].map(cb => +cb.dataset.idx));
  const nSamp = scorerMatrix.samples.length;
  lastScoredRows = [];

  for (let j = 0; j < nSamp; j++) {{
    const votes = Object.fromEntries(classes.map(c => [c, 0]));
    const denom = Object.fromEntries(classes.map(c => [c, 0]));
    let totalUsable = 0, minUsable = Infinity, missingContrast = false;

    contrasts.forEach(([c1, c2]) => {{
      const sub = panel.pairs.filter(pr => pr.class_a === c1 && pr.class_b === c2);
      let u = 0, vSum = 0;
      sub.forEach(pr => {{
        const va = scorerMatrix.expr[pr.gene_a]?.[j];
        const vb = scorerMatrix.expr[pr.gene_b]?.[j];
        if (va !== undefined && vb !== undefined && !Number.isNaN(va) && !Number.isNaN(vb)) {{
          u++;
          vSum += (va > vb ? 1 : (va === vb ? 0.5 : 0));
        }}
      }});
      totalUsable += u;
      if (u < minUsable) minUsable = u;
      if (u < 1) {{
        missingContrast = true;
      }} else {{
        const prop = vSum / u;
        votes[c1] += prop; denom[c1] += 1;
        votes[c2] += (1 - prop); denom[c2] += 1;
      }}
    }});

    const scores = {{}};
    let best = -Infinity;
    classes.forEach(c => {{
      scores[c] = missingContrast ? null : Number((100 * votes[c] / denom[c]).toFixed(2));
      if (scores[c] !== null && scores[c] > best) best = scores[c];
    }});
    const tops = missingContrast ? [] : classes.filter(c => Math.abs(scores[c] - best) < 1e-6);
    const covStatus = missingContrast ? "missing_contrast" : (totalUsable < panel.pairs.length ? "partial" : "complete");

    lastScoredRows.push({{
      sample: scorerMatrix.samples[j],
      role: normIdx.has(j) ? "Normal_Control" : "Tumour",
      scores,
      top_score: missingContrast ? null : best,
      n_top: missingContrast ? null : tops.length,
      preferred: missingContrast ? "NA" : (tops.length === 1 ? tops[0] : "Tie"),
      pairs_evaluated: totalUsable,
      pairs_in_panel: panel.pairs.length,
      min_pairs_per_contrast: minUsable === Infinity ? 0 : minUsable,
      coverage_status: covStatus
    }});
  }}

  document.getElementById("sc-results-wrap").style.display = "block";
  document.getElementById("sc-export-btn").style.display = "inline-block";

  // Group summary
  const tumRows = lastScoredRows.filter(r => r.role === "Tumour" && r.coverage_status !== "missing_contrast");
  const nrmRows = lastScoredRows.filter(r => r.role === "Normal_Control" && r.coverage_status !== "missing_contrast");
  const useWithin = nrmRows.length > 0;
  document.getElementById("sc-group-sub").innerHTML =
    `Panel: <strong>${{panel.label}}</strong> | Tumour profiles scored: <strong>${{tumRows.length}}</strong> | ` +
    (useWithin ? `Normal reference: <span class="badge b-good">[W] Same-study uploaded controls (n=${{nrmRows.length}})</span>`
               : `Normal reference: <span class="badge b-alt">[X] Built-in atlas pooled organ normal</span>`);

  const userOverlayPoints = [];
  document.querySelector("#tbl-scorer-group tbody").innerHTML = classes.map(cl => {{
    const tMed = medianOf(tumRows.map(r => r.scores[cl]));
    const refInfo = panel.refs[cl] || {{}};
    const nMed = useWithin ? medianOf(nrmRows.map(r => r.scores[cl])) : (refInfo.atlas_normal ?? null);
    const dTN = (tMed !== null && nMed !== null) ? Number((tMed - nMed).toFixed(2)) : null;
    const hMed = refInfo.human_median ?? null;
    const dHum = (tMed !== null && hMed !== null) ? Number((tMed - hMed).toFixed(2)) : null;
    const hQ25 = refInfo.human_q25 ?? null;
    const reachQ25 = (tMed !== null && hQ25 !== null) ? (tMed >= hQ25 - 1e-9) : null;

    let verdict = "<span class='badge'>Insufficient data</span>";
    if (dTN !== null && dHum !== null) {{
      userOverlayPoints.push({{ subtype: cl, cancer: panel.cancer, dTN, dHum, tMed }});
      if (dTN >= 20 - 1e-9 && dHum >= -20 - 1e-9) {{
        verdict = "<span class='badge b-good'>Meets both (+20 / &minus;20)</span>";
      }} else if ((reachQ25 || dHum >= -20) && dTN <= 0) {{
        verdict = "<span class='badge b-bad'>Organ-mimicry warning (&Delta;T&minus;N &le; 0)</span>";
      }} else if (dTN >= 20 - 1e-9) {{
        verdict = "<span class='badge b-alt'>Above normal (+20), below patient (&minus;20)</span>";
      }} else {{
        verdict = "<span class='badge b-warn'>Below +20 normal-gain threshold</span>";
      }}
    }}
    const fmt = v => v === null ? "&ndash;" : v.toFixed(2);
    const sgn = v => v === null ? "&ndash;" : ((v > 0 ? "+" : "") + v.toFixed(2));
    return `<tr>
      <td><strong>${{cl}}</strong></td>
      <td><strong>${{fmt(tMed)}}</strong> (${{tumRows.length}})</td>
      <td>${{fmt(nMed)}} ${{useWithin ? "<span class='badge b-good'>W</span>" : "<span class='badge b-alt'>X</span>"}}</td>
      <td><strong>${{sgn(dTN)}}</strong></td>
      <td>${{fmt(hMed)}}</td>
      <td><strong>${{sgn(dHum)}}</strong></td>
      <td>${{hQ25 === null ? "&ndash;" : `${{hQ25.toFixed(1)}} (${{reachQ25 ? "Yes" : "No"}})`}}</td>
      <td>${{verdict}}</td>
    </tr>`;
  }}).join("");

  renderScorerQuadrant(userOverlayPoints);

  // Per-sample table
  let sh = `<thead><tr><th>Sample</th><th>Role</th>${{classes.map(c => `<th>${{c}}</th>`).join("")}}<th>Preferred</th><th>Pairs</th><th>Min/Contrast</th><th>Coverage QC</th></tr></thead><tbody>`;
  sh += lastScoredRows.map(r => {{
    const covBadge = r.coverage_status === "complete" ? "<span class='badge b-good'>complete</span>"
      : (r.coverage_status === "partial" ? "<span class='badge b-warn'>partial</span>" : "<span class='badge b-bad'>missing_contrast</span>");
    const roleBadge = r.role === "Normal_Control" ? "<span class='badge b-alt'>Normal [W]</span>" : "<span class='badge'>Tumour</span>";
    return `<tr><td><strong>${{r.sample}}</strong></td><td>${{roleBadge}}</td>` +
      classes.map(c => `<td>${{r.scores[c] === null ? "NA" : r.scores[c].toFixed(2)}}</td>`).join("") +
      `<td><strong>${{r.preferred}}</strong></td><td>${{r.pairs_evaluated}}/${{r.pairs_in_panel}}</td><td>${{r.min_pairs_per_contrast}}</td><td>${{covBadge}}</td></tr>`;
  }}).join("");
  document.getElementById("tbl-scorer-samples").innerHTML = sh + "</tbody>";
}}

function renderScorerQuadrant(userPts) {{
  const svg = document.getElementById("svg-scorer-quad");
  const W=600, H=390, ml=56, mr=22, mt=18, mb=46, xMin=-48, xMax=48, yMin=-72, yMax=12;
  const sx = x => ml + (Math.max(xMin, Math.min(xMax, x)) - xMin)/(xMax - xMin)*(W - ml - mr);
  const sy = y => H - mb - (Math.max(yMin, Math.min(yMax, y)) - yMin)/(yMax - yMin)*(H - mt - mb);
  let s = `<rect x="${{sx(20)}}" y="${{sy(12)}}" width="${{sx(48)-sx(20)}}" height="${{sy(-20)-sy(12)}}" fill="#dcfce7" opacity="0.75"/>`;
  [-40,-20,0,20,40].forEach(x => {{
    s += `<line x1="${{sx(x)}}" y1="${{mt}}" x2="${{sx(x)}}" y2="${{H-mb}}" stroke="${{x===20?'#15803d':'#e2e8f0'}}" stroke-dasharray="${{x===20?'5,3':(x===0?'2,2':'')}}"/>`;
    s += `<text x="${{sx(x)}}" y="${{H-mb+16}}" text-anchor="middle" font-size="11" fill="#475569">${{x}}</text>`;
  }});
  [-60,-40,-20,0].forEach(y => {{
    s += `<line x1="${{ml}}" y1="${{sy(y)}}" x2="${{W-mr}}" y2="${{sy(y)}}" stroke="${{y===-20?'#334155':'#e2e8f0'}}" stroke-dasharray="${{y===-20?'5,3':(y===0?'2,2':'')}}"/>`;
    s += `<text x="${{ml-8}}" y="${{sy(y)+4}}" text-anchor="end" font-size="11" fill="#475569">${{y}}</text>`;
  }});
  s += `<line x1="${{ml}}" y1="${{H-mb}}" x2="${{W-mr}}" y2="${{H-mb}}" stroke="#334155" stroke-width="1.3"/><line x1="${{ml}}" y1="${{mt}}" x2="${{ml}}" y2="${{H-mb}}" stroke="#334155" stroke-width="1.3"/>`;
  s += `<text x="${{(ml+W-mr)/2}}" y="${{H-10}}" text-anchor="middle" font-size="11.8" font-weight="600">Tumour &minus; normal reference (&Delta;T&minus;N, points)</text>`;
  s += `<text transform="rotate(-90 15 ${{(mt+H-mb)/2}})" x="15" y="${{(mt+H-mb)/2}}" text-anchor="middle" font-size="11.8" font-weight="600">Tumour &minus; held-out patient median (points)</text>`;

  // Background 19 atlas benchmark points
  DATA.two_axis.forEach(r => {{
    const cx = sx(r.primary_specificity), cy = sy(r.proximity), col = PAL[r.cancer] || "#64748b";
    s += `<circle cx="${{cx}}" cy="${{cy}}" r="4.5" fill="${{col}}" opacity="0.32" stroke="#334155" stroke-width="0.6"/>`;
  }});

  // Foreground user cohort points (gold stars / bold labels)
  userPts.forEach(u => {{
    const cx = sx(u.dTN), cy = sy(u.dHum);
    s += `<circle cx="${{cx}}" cy="${{cy}}" r="8.5" fill="#f59e0b" stroke="#0f172a" stroke-width="1.8"/>`;
    s += `<text x="${{cx+11}}" y="${{cy+4}}" font-size="11.5" font-weight="700" fill="#0f172a">${{u.subtype}} (${{u.tMed.toFixed(1)}})</text>`;
  }});
  svg.innerHTML = s;
}}

function exportScoredCSV() {{
  if (!lastScoredRows.length) return;
  const pid = document.getElementById("sc-panel").value;
  const classes = DATA.web_panels[pid].classes;
  const hdr = ["sample","role", ...classes, "top_score","n_top","preferred","pairs_evaluated","pairs_in_panel","min_pairs_per_contrast","coverage_status"];
  const lines = [hdr.join(",")].concat(lastScoredRows.map(r => {{
    const vals = [r.sample, r.role, ...classes.map(c => r.scores[c] ?? "NA"), r.top_score ?? "NA", r.n_top ?? "NA", r.preferred, r.pairs_evaluated, r.pairs_in_panel, r.min_pairs_per_contrast, r.coverage_status];
    return vals.map(v => `"${{String(v).replace(/"/g,'""')}}"`).join(",");
  }}));
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([lines.join("\\n")], {{type:"text/csv"}}));
  a.download = `scored_${{pid}}_results.csv`;
  a.click();
}}

populateScorerPanels(); renderTwoAxis(); renderSwaps(); renderPdacExt(); populateCancers(); renderModelTable(); renderParadoxes(); renderDrivers(); renderTME(); renderTherapy();
</script>
</body>
</html>
"""

out_html = nc / ("offline_atlas" if (nc / "offline_atlas").is_dir() else "web_atlas") / "PanCancer_MouseSubtype_Atlas.html"
out_html.parent.mkdir(parents=True, exist_ok=True)
out_html.write_text(html, encoding="utf-8")
print(f"Saved offline atlas: {out_html} ({out_html.stat().st_size/1024:.1f} KB)")
