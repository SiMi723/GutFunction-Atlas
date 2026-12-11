"""End-to-end GutFunction Atlas Python research pipeline (Stages C, D, Stats, ML, XAI).

Reads aligned tables exported by scripts/03_extract_metagenomic_data.R and executes:
1. Quality control, pathway partitioning (unstratified vs stratified vs technical), and processed export.
2. Cohort baseline characteristics & alpha/beta diversity (PCoA + PERMANOVA).
3. Differential taxonomic & pathway abundance analysis (Mann-Whitney U, Cliff's delta, BH FDR,
   CLR mean difference with 95% bootstrap CI, plus age/gender/BMI covariate-adjusted sensitivity analysis).
4. Leakage-safe comparative ML evaluation (Model A: Taxonomy, Model B: Pathways, Model C: Combined).
5. Explainable AI (CV permutation importance + held-out SHAP + modality attribution).
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys

os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")

import joblib
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = PROJECT_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from gutfunction.analysis.diversity import (  # noqa: E402
    compute_alpha_diversity,
    compute_distance_matrix,
    compute_pcoa,
    run_permanova,
)
from gutfunction.analysis.plots import (  # noqa: E402
    plot_alpha_diversity,
    plot_beta_pcoa,
    plot_explainability_summary,
    plot_model_comparison,
    plot_volcano,
)
from gutfunction.config import ensure_output_dirs, load_config  # noqa: E402
from gutfunction.data.loader import load_and_align_raw_tables  # noqa: E402
from gutfunction.explainability.interpret import (  # noqa: E402
    compute_cv_permutation_importance,
    compute_shap_summary,
)
from gutfunction.models.experiment import run_comparative_ml_experiment  # noqa: E402
from gutfunction.preprocessing.qc import (  # noqa: E402
    CLRTransformer,
    PrevalenceFilter,
    compute_qc_report,
    partition_pathway_features,
)
from gutfunction.statistics.differential import (  # noqa: E402
    run_covariate_adjusted_clr_tests,
    run_differential_analysis,
)


def summarize_cohort_demographics(meta: pd.DataFrame, y: pd.Series, pos_label: str, neg_label: str) -> pd.DataFrame:
    """Compute baseline cohort demographic table stratified by phenotype."""
    work = meta.copy()
    work["group"] = np.where(y.loc[work.index] == 1, pos_label, neg_label)
    rows = []
    for grp, gdf in work.groupby("group"):
        row = {
            "group": grp,
            "n_subjects": int(len(gdf)),
            "age_mean": float(gdf["age"].mean()) if "age" in gdf else np.nan,
            "age_sd": float(gdf["age"].std(ddof=1)) if "age" in gdf else np.nan,
            "age_median": float(gdf["age"].median()) if "age" in gdf else np.nan,
            "bmi_mean": float(gdf["BMI"].mean()) if "BMI" in gdf else np.nan,
            "bmi_sd": float(gdf["BMI"].std(ddof=1)) if "BMI" in gdf else np.nan,
            "bmi_missing": int(gdf["BMI"].isna().sum()) if "BMI" in gdf else len(gdf),
            "pct_male": float((gdf["gender"] == "male").mean() * 100.0) if "gender" in gdf else np.nan,
            "median_read_depth": float(gdf["number_reads"].median()) if "number_reads" in gdf else np.nan,
        }
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    xai_only = "--xai-only" in sys.argv[1:]
    cfg = load_config()
    ensure_output_dirs(cfg)
    seed = int(cfg["project"]["random_seed"])

    raw_dir = Path(cfg["resolved_paths"]["data_raw"])
    proc_dir = Path(cfg["resolved_paths"]["data_processed"])
    fig_dir = Path(cfg["resolved_paths"]["results_figures"])
    met_dir = Path(cfg["resolved_paths"]["results_metrics"])
    rep_dir = Path(cfg["resolved_paths"]["results_reports"])

    cohort_cfg = cfg["cohort"]
    prep_cfg = cfg["preprocessing"]
    stat_cfg = cfg["statistics"]
    ml_cfg = cfg["modeling"]

    print("=== GutFunction Atlas: Running Python Research Pipeline ===")

    if xai_only:
        meta_df = pd.read_parquet(proc_dir / "metadata.parquet")
        tax_raw = pd.read_parquet(proc_dir / "taxonomy_raw.parquet")
        pw_unstrat = pd.read_parquet(proc_dir / "pathway_unstratified_raw.parquet")
        y = (meta_df[cohort_cfg["target_column"]] == cohort_cfg["positive_label"]).astype(int)
        y.name = "target"
        subject_ids = meta_df[cohort_cfg["subject_id_col"]].astype(str)

        summary_df = pd.read_csv(met_dir / "ml_summary_metrics.csv")
        combined_summary = summary_df[summary_df["feature_set"] == "Model C: Combined"]
        best_combined_row = combined_summary.sort_values("roc_auc_mean", ascending=False).iloc[0]
        best_combined_model = str(best_combined_row["model"])
        best_pipe = joblib.load(met_dir / f"reference_combined_{best_combined_model}.joblib")
        diff_tax = pd.read_csv(met_dir / "differential_taxonomy.csv")
        diff_pw = pd.read_csv(met_dir / "differential_pathways.csv")
        cv_desc = f"RepeatedStratifiedKFold(n_splits={ml_cfg['cv_folds']}, n_repeats={ml_cfg['cv_repeats']}) on independent subjects"
        n_tax_filtered = len(diff_tax)
        n_pw_filtered = len(diff_pw)
        print(f"Loaded existing Combined model for XAI: {best_combined_model} (ROC-AUC={best_combined_row['roc_auc_mean']:.4f})")
    else:
        # 1. Load & Align
        data = load_and_align_raw_tables(
            raw_dir=raw_dir,
            target_column=cohort_cfg["target_column"],
            positive_label=cohort_cfg["positive_label"],
            negative_label=cohort_cfg["negative_label"],
            subject_id_col=cohort_cfg["subject_id_col"],
            sample_id_col=cohort_cfg["sample_id_col"],
            deduplicate_subjects=True,
            repeated_measures_strategy=cohort_cfg["repeated_measures_strategy"],
        )
        print("Cohort alignment audit:", json.dumps(data.audit_log, indent=2))

        # 2. Pathway feature partitioning (Stage D biological rigor)
        pw_part = partition_pathway_features(
            data.pathways,
            technical_prefixes=tuple(prep_cfg["technical_pathway_prefixes"]),
        )
        print("Pathway partition summary:", json.dumps(pw_part.stats, indent=2))

        # Select unstratified non-technical pathways for primary community functional profiling
        pw_unstrat = data.pathways[pw_part.unstratified_columns].copy()
        pw_tech = data.pathways[pw_part.technical_columns].copy()

        # 3. QC reports (Stage C)
        tax_qc_summary, tax_sample_qc, tax_feat_qc = compute_qc_report(data.taxonomy, "taxonomy_species")
        pw_qc_summary, pw_sample_qc, pw_feat_qc = compute_qc_report(pw_unstrat, "pathway_unstratified")

        qc_report = {
            "alignment": data.audit_log,
            "pathway_partition": pw_part.stats,
            "taxonomy_qc": tax_qc_summary,
            "pathway_unstratified_qc": pw_qc_summary,
        }
        with (rep_dir / "qc_summary.json").open("w", encoding="utf-8") as fh:
            json.dump(qc_report, fh, indent=2)

        tax_feat_qc.to_csv(rep_dir / "taxonomy_feature_qc.csv", index=False)
        pw_feat_qc.to_csv(rep_dir / "pathway_feature_qc.csv", index=False)
        tax_sample_qc.to_csv(rep_dir / "taxonomy_sample_qc.csv", index=False)
        pw_sample_qc.to_csv(rep_dir / "pathway_sample_qc.csv", index=False)
        if not pw_tech.empty:
            pw_tech.to_csv(proc_dir / "pathway_technical_categories.csv")

        # Export clean processed datasets
        data.metadata.to_parquet(proc_dir / "metadata.parquet")
        data.taxonomy.to_parquet(proc_dir / "taxonomy_raw.parquet")
        pw_unstrat.to_parquet(proc_dir / "pathway_unstratified_raw.parquet")
        tax_raw = data.taxonomy
        y = data.y
        subject_ids = data.subject_ids

        # 4. Demographics & Diversity Analysis
        demo_df = summarize_cohort_demographics(
            data.metadata, y, cohort_cfg["positive_label"], cohort_cfg["negative_label"]
        )
        demo_df.to_csv(rep_dir / "cohort_demographics.csv", index=False)

        pos_mask = (y == 1).to_numpy()
        cov_balance = {}
        if "age" in data.metadata:
            _, p_age = stats.mannwhitneyu(
                data.metadata.loc[pos_mask, "age"].dropna(),
                data.metadata.loc[~pos_mask, "age"].dropna(),
            )
            cov_balance["age_mannwhitney_p"] = float(p_age)
        if "BMI" in data.metadata:
            _, p_bmi = stats.mannwhitneyu(
                data.metadata.loc[pos_mask, "BMI"].dropna(),
                data.metadata.loc[~pos_mask, "BMI"].dropna(),
            )
            cov_balance["bmi_mannwhitney_p"] = float(p_bmi)
        if "gender" in data.metadata:
            ct = pd.crosstab(y, data.metadata["gender"])
            _, p_sex, _, _ = stats.chi2_contingency(ct)
            cov_balance["gender_chi2_p"] = float(p_sex)

        alpha_tax = compute_alpha_diversity(tax_raw, prefix="tax")
        alpha_pw = compute_alpha_diversity(pw_unstrat, prefix="pw")
        alpha_all = pd.concat([alpha_tax, alpha_pw], axis=1)
        alpha_all.to_csv(met_dir / "alpha_diversity.csv")

        alpha_tests = []
        for col in alpha_all.columns:
            v_pos = alpha_all.loc[pos_mask, col]
            v_neg = alpha_all.loc[~pos_mask, col]
            u_st, p_v = stats.mannwhitneyu(v_pos, v_neg, alternative="two-sided")
            delta = (2.0 * u_st) / (len(v_pos) * len(v_neg)) - 1.0
            alpha_tests.append(
                {
                    "metric": col,
                    "case_median": float(v_pos.median()),
                    "control_median": float(v_neg.median()),
                    "cliffs_delta": float(delta),
                    "p_value": float(p_v),
                }
            )
        pd.DataFrame(alpha_tests).to_csv(met_dir / "alpha_diversity_tests.csv", index=False)

        label_series = pd.Series(
            np.where(y == 1, cohort_cfg["positive_label"], cohort_cfg["negative_label"]),
            index=y.index,
            name="Phenotype",
        )
        plot_alpha_diversity(alpha_all, label_series, fig_dir / "alpha_diversity.png")

        min_prev = float(prep_cfg["min_prevalence_fraction"])
        tax_pf = PrevalenceFilter(min_prevalence=min_prev)
        tax_filt_df = pd.DataFrame(
            tax_pf.fit_transform(tax_raw), index=tax_raw.index, columns=tax_pf.get_feature_names_out()
        )
        pw_pf = PrevalenceFilter(min_prevalence=min_prev)
        pw_filt_df = pd.DataFrame(
            pw_pf.fit_transform(pw_unstrat), index=pw_unstrat.index, columns=pw_pf.get_feature_names_out()
        )

        tax_clr_df = pd.DataFrame(
            CLRTransformer().fit_transform(tax_filt_df), index=tax_filt_df.index, columns=tax_filt_df.columns
        )
        pw_clr_df = pd.DataFrame(
            CLRTransformer().fit_transform(pw_filt_df), index=pw_filt_df.index, columns=pw_filt_df.columns
        )

        tax_aitch_dist = compute_distance_matrix(tax_clr_df, metric="euclidean")
        pw_aitch_dist = compute_distance_matrix(pw_clr_df, metric="euclidean")
        tax_bc_dist = compute_distance_matrix(tax_filt_df, metric="braycurtis")
        pw_bc_dist = compute_distance_matrix(pw_filt_df, metric="braycurtis")

        n_perm = int(stat_cfg["permutations_permanova"])
        permanova_results = {
            "taxonomy_aitchison": run_permanova(tax_aitch_dist, label_series, n_permutations=n_perm, seed=seed),
            "pathway_aitchison": run_permanova(pw_aitch_dist, label_series, n_permutations=n_perm, seed=seed),
            "taxonomy_braycurtis": run_permanova(tax_bc_dist, label_series, n_permutations=n_perm, seed=seed),
            "pathway_braycurtis": run_permanova(pw_bc_dist, label_series, n_permutations=n_perm, seed=seed),
            "covariate_balance": cov_balance,
        }
        with (met_dir / "permanova_and_balance.json").open("w", encoding="utf-8") as fh:
            json.dump(permanova_results, fh, indent=2)

        tax_pcoa, tax_var = compute_pcoa(tax_aitch_dist, n_components=3)
        pw_pcoa, pw_var = compute_pcoa(pw_aitch_dist, n_components=3)
        tax_pcoa.to_csv(met_dir / "taxonomy_aitchison_pcoa.csv")
        pw_pcoa.to_csv(met_dir / "pathway_aitchison_pcoa.csv")
        plot_beta_pcoa(
            tax_pcoa,
            tax_var,
            pw_pcoa,
            pw_var,
            label_series,
            permanova_results["taxonomy_aitchison"],
            permanova_results["pathway_aitchison"],
            fig_dir / "beta_diversity_pcoa.png",
        )

        print("Running differential abundance analysis...")
        diff_tax = run_differential_analysis(
            tax_filt_df,
            tax_clr_df,
            y,
            alpha=float(stat_cfg["alpha"]),
            fdr_method=stat_cfg["fdr_method"],
            n_bootstrap=int(stat_cfg["n_bootstrap"]),
            seed=seed,
        )
        diff_pw = run_differential_analysis(
            pw_filt_df,
            pw_clr_df,
            y,
            alpha=float(stat_cfg["alpha"]),
            fdr_method=stat_cfg["fdr_method"],
            n_bootstrap=int(stat_cfg["n_bootstrap"]),
            seed=seed,
        )

        cov_cols = [c for c in ("age", "gender", "BMI") if c in data.metadata.columns]
        if cov_cols:
            adj_tax = run_covariate_adjusted_clr_tests(tax_clr_df, data.metadata, y, cov_cols)
            adj_pw = run_covariate_adjusted_clr_tests(pw_clr_df, data.metadata, y, cov_cols)
            if not adj_tax.empty:
                diff_tax = diff_tax.merge(adj_tax, on="feature", how="left")
            if not adj_pw.empty:
                diff_pw = diff_pw.merge(adj_pw, on="feature", how="left")

        diff_tax.to_csv(met_dir / "differential_taxonomy.csv", index=False)
        diff_pw.to_csv(met_dir / "differential_pathways.csv", index=False)

        plot_volcano(
            diff_tax,
            f"Differential Species Abundance ({cohort_cfg['positive_label']} vs {cohort_cfg['negative_label']})",
            fig_dir / "volcano_taxonomy.png",
        )
        plot_volcano(
            diff_pw,
            f"Differential Functional Pathways ({cohort_cfg['positive_label']} vs {cohort_cfg['negative_label']})",
            fig_dir / "volcano_pathways.png",
        )

        print("Running leakage-safe comparative ML experiment...")
        exp_res = run_comparative_ml_experiment(
            taxonomy_df=tax_raw,
            pathway_df=pw_unstrat,
            y=y,
            subject_ids=subject_ids,
            min_prevalence=min_prev,
            pathway_transform="clr",
            n_splits=int(ml_cfg["cv_folds"]),
            n_repeats=int(ml_cfg["cv_repeats"]),
            seed=seed,
            model_names=tuple(ml_cfg["models"]),
            tune_hyperparameters=True,
        )

        exp_res.fold_metrics.to_csv(met_dir / "ml_fold_metrics.csv", index=False)
        exp_res.summary_metrics.to_csv(met_dir / "ml_summary_metrics.csv", index=False)
        exp_res.oof_predictions.to_csv(met_dir / "ml_oof_predictions.csv", index=False)
        plot_model_comparison(exp_res.summary_metrics, exp_res.oof_predictions, fig_dir)

        paired_rows = []
        for mname in ml_cfg["models"]:
            sub_m = exp_res.fold_metrics[exp_res.fold_metrics["model"] == mname]
            piv = sub_m.pivot(index="split_idx", columns="feature_set_key", values="roc_auc")
            for comp_col, label in [("pathway_only", "Pathways - Taxonomy"), ("combined", "Combined - Taxonomy")]:
                diff_vals = piv[comp_col] - piv["taxonomy_only"]
                t_stat, p_val = stats.ttest_rel(piv[comp_col], piv["taxonomy_only"])
                paired_rows.append(
                    {
                        "model": mname,
                        "comparison": label,
                        "mean_roc_auc_diff": float(diff_vals.mean()),
                        "sd_roc_auc_diff": float(diff_vals.std(ddof=1)),
                        "paired_t_stat": float(t_stat),
                        "paired_p_value": float(p_val),
                    }
                )
        pd.DataFrame(paired_rows).to_csv(met_dir / "ml_paired_comparisons.csv", index=False)

        combined_summary = exp_res.summary_metrics[exp_res.summary_metrics["feature_set"] == "Model C: Combined"]
        best_combined_row = combined_summary.sort_values("roc_auc_mean", ascending=False).iloc[0]
        best_combined_model = str(best_combined_row["model"])
        print(f"Best Combined model for XAI: {best_combined_model} (ROC-AUC={best_combined_row['roc_auc_mean']:.4f})")

        best_pipe = exp_res.fitted_full_pipelines[("Model C: Combined", best_combined_model)]
        joblib.dump(best_pipe, met_dir / f"reference_combined_{best_combined_model}.joblib")
        cv_desc = exp_res.cv_strategy_description
        n_tax_filtered = int(tax_filt_df.shape[1])
        n_pw_filtered = int(pw_filt_df.shape[1])

    # 7. Explainable AI (CV Permutation Importance + Held-Out SHAP)
    print("Running Explainable AI analysis...")
    perm_df = compute_cv_permutation_importance(
        taxonomy_df=tax_raw,
        pathway_df=pw_unstrat,
        y=y,
        subject_ids=subject_ids,
        reference_pipeline=best_pipe,
        feature_set_key="combined",
        n_splits=int(ml_cfg["cv_folds"]),
        n_repeats=5,
        seed=seed,
    )
    perm_df.to_csv(met_dir / "xai_permutation_importance.csv", index=False)

    shap_df, shap_vals, X_te_t, feat_names = compute_shap_summary(
        taxonomy_df=tax_raw,
        pathway_df=pw_unstrat,
        y=y,
        reference_pipeline=best_pipe,
        model_name=best_combined_model,
        seed=seed,
    )
    shap_df.to_csv(met_dir / "xai_shap_summary.csv", index=False)

    # Modality attribution breakdown
    mod_shap = (
        shap_df.groupby("modality", as_index=False)
        .agg(
            n_features=("feature", "count"),
            total_mean_abs_shap=("mean_abs_shap", "sum"),
            avg_mean_abs_shap=("mean_abs_shap", "mean"),
        )
    )
    mod_shap["share_of_total_abs_shap"] = mod_shap["total_mean_abs_shap"] / mod_shap["total_mean_abs_shap"].sum()
    mod_perm = (
        perm_df.groupby("modality", as_index=False)
        .agg(
            total_positive_perm=("perm_importance_mean", lambda s: float(np.sum(np.maximum(s, 0.0)))),
            top10_count=("perm_importance_mean", lambda s: int((s >= perm_df["perm_importance_mean"].nlargest(10).min()).sum())),
        )
    )
    mod_summary = mod_shap.merge(mod_perm, on="modality", how="left")
    mod_summary.to_csv(met_dir / "xai_modality_contribution.csv", index=False)

    plot_explainability_summary(perm_df, shap_df, fig_dir / "explainability_top_features.png", top_k=15)

    run_metadata = {
        "cv_strategy": cv_desc,
        "best_combined_model": best_combined_model,
        "n_tax_filtered": n_tax_filtered,
        "n_pw_filtered": n_pw_filtered,
        "n_diff_tax_fdr05": int(diff_tax["significant_fdr_05"].sum()),
        "n_diff_pw_fdr05": int(diff_pw["significant_fdr_05"].sum()),
    }
    with (rep_dir / "pipeline_run_summary.json").open("w", encoding="utf-8") as fh:
        json.dump(run_metadata, fh, indent=2)

    print("=== Pipeline Completed Successfully ===")


if __name__ == "__main__":
    main()
