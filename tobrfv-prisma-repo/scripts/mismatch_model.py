#!/usr/bin/env python3
"""Validated metadata model: what predicts country-attribution mismatch?

One question, one model, leakage-safe by construction. Among records with
both a biological sample country and a submitter/reference country, predict
whether the two differ, from record characteristics only.

Leakage rules (enforced, not optional):
- submitter/reference country is NEVER a feature (it defines the label).
- sample country is NEVER a feature; it is the GroupKFold grouping variable,
  so validation measures generalization to unseen sampling countries.
- IDs/accessions are never features.
- Records whose submitter country was filled by fallback from the sample
  country (submitter_ref_country_source = "fallback_sample_country") are
  EXCLUDED: their mismatch label is 0 by construction, not by observation,
  so keeping them contaminates the label and biases prevalence.

Validation: GroupKFold by sample country; pooled out-of-fold predictions.
Baselines: prevalence dummy and logistic regression. Model: LightGBM if
available, else XGBoost, else sklearn HistGradientBoosting.
Primary metric: PR-AUC (mismatch prevalence is ~0.21). Importance:
permutation importance on out-of-fold predictions (grouped by feature).

Interpretation guardrail for the manuscript: this model predicts attribution
discrepancy from record characteristics. It does not identify movement
routes, direction, or biological mechanisms.

Usage:
  python3 mismatch_model.py --input 03_tobrfv_stratified_records.tsv \
      --out-dir results/mismatch_model

Outputs: mismatch_model_results.json, mismatch_model_oof.csv
Reusable across the five PRISMA datasets via column-name candidates.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SAMPLE_CANDS = ["sample_country", "collection_country", "country_sample"]
SUBMITTER_CANDS = ["submitter_ref_country", "submitter_country", "reference_country"]
HOST_CANDS = ["host_scientific", "host", "host_or_source"]
STRATUM_CANDS = ["genome_stratum", "stratum", "completeness"]
LENGTH_CANDS = ["length", "seq_length", "sequence_length"]
YEAR_CANDS = ["year_analysis", "analysis_year", "collection_year", "year"]
ACC_CANDS = ["accession", "accession_version", "id"]
SUBMITTER_SOURCE_CANDS = ["submitter_ref_country_source",
                          "submitter_country_source"]
COUNTRY_SYNONYMS = {"united states": "USA", "united states of america": "USA",
                    "us": "USA", "u.s.a.": "USA",
                    "united kingdom": "United Kingdom", "uk": "United Kingdom",
                    "u.k.": "United Kingdom"}

TOMATO = {"solanum lycopersicum", "tomato"}
PEPPER = {"capsicum annuum", "pepper"}
INVALID = {"", "nan", "none", "unknown", "not available", "missing", "na", "n/a"}


def pick_col(df, cands, required=True):
    for c in cands:
        if c in df.columns:
            return c
    if required:
        sys.exit(f"ERROR: none of {cands} found. Columns: {list(df.columns)}")
    return None


def valid(v):
    return isinstance(v, str) and v.strip().lower() not in INVALID


def normalize_country(v):
    s = str(v).strip()
    return COUNTRY_SYNONYMS.get(s.lower(), s)


def host_category(v):
    if not valid(v):
        return "missing"
    s = v.strip().lower()
    if s in TOMATO:
        return "tomato"
    if s in PEPPER:
        return "pepper"
    return "other"


def stratum_category(v):
    if not valid(v):
        return "missing"
    s = v.strip().lower()
    if "complete" in s and "near" not in s:
        return "complete"
    if "near" in s:
        return "near_complete"
    if "partial" in s or "subgenomic" in s or "fragment" in s:
        return "partial"
    return "other"


def build_features(df, cols):
    """Return feature DataFrame. No submitter/sample country, no IDs."""
    feats = pd.DataFrame(index=df.index)
    feats["host_cat"] = df[cols["host"]].map(host_category)
    feats["stratum_cat"] = df[cols["stratum"]].map(stratum_category)
    length = pd.to_numeric(df[cols["length"]], errors="coerce")
    feats["log10_length"] = np.log10(length.where(length > 0))
    feats["year"] = pd.to_numeric(df[cols["year"]], errors="coerce")
    # no host_known flag: host_cat == "missing" already encodes it, and a
    # duplicate feature would split permutation importance for host.
    # hard guard: nothing derived from the submitter country may enter
    for c in feats.columns:
        assert "submitter" not in c and "sample" not in c, c
    return feats


def make_model(seed):
    try:
        from lightgbm import LGBMClassifier
        return "lightgbm", LGBMClassifier(
            n_estimators=300, learning_rate=0.05, num_leaves=15,
            min_child_samples=20, subsample=0.9, colsample_bytree=0.9,
            random_state=seed, verbose=-1)
    except ImportError:
        pass
    try:
        from xgboost import XGBClassifier
        return "xgboost", XGBClassifier(
            n_estimators=300, learning_rate=0.05, max_depth=3,
            subsample=0.9, colsample_bytree=0.9, eval_metric="logloss",
            random_state=seed)
    except ImportError:
        pass
    from sklearn.ensemble import HistGradientBoostingClassifier
    return "hist_gradient_boosting", HistGradientBoostingClassifier(
        max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
        min_samples_leaf=20, random_state=seed)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", required=True, help="stratified records TSV/CSV")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    try:
        from sklearn.compose import ColumnTransformer
        from sklearn.impute import SimpleImputer
        from sklearn.linear_model import LogisticRegression
        from sklearn.metrics import (average_precision_score, brier_score_loss,
                                     log_loss, roc_auc_score)
        from sklearn.model_selection import GroupKFold
        from sklearn.pipeline import Pipeline
        from sklearn.preprocessing import OneHotEncoder, StandardScaler
    except ImportError:
        sys.exit("ERROR: scikit-learn is required (pip install scikit-learn).")

    sep = "\t" if args.input.endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(args.input, sep=sep, dtype=str, keep_default_na=False)
    cols = {
        "sample": pick_col(df, SAMPLE_CANDS),
        "submitter": pick_col(df, SUBMITTER_CANDS),
        "host": pick_col(df, HOST_CANDS),
        "stratum": pick_col(df, STRATUM_CANDS),
        "length": pick_col(df, LENGTH_CANDS),
        "year": pick_col(df, YEAR_CANDS),
        "accession": pick_col(df, ACC_CANDS, required=False),
        "submitter_source": pick_col(df, SUBMITTER_SOURCE_CANDS,
                                     required=False),
    }

    comp = df[df[cols["sample"]].map(valid) & df[cols["submitter"]].map(valid)].copy()
    n_both = len(comp)
    # Fallback gate: a submitter country copied from the sample country
    # forces mismatch = 0. Those records carry no observed label.
    n_fallback = 0
    if cols["submitter_source"]:
        is_fallback = (comp[cols["submitter_source"]].str.strip().str.lower()
                       .str.contains("fallback", na=False))
        n_fallback = int(is_fallback.sum())
        comp = comp[~is_fallback].copy()
    if len(comp) == 0:
        sys.exit("ERROR: no comparable records (both countries present, "
                 "fallback-filled submitter countries excluded).")
    sample_norm = comp[cols["sample"]].map(normalize_country)
    submitter_norm = comp[cols["submitter"]].map(normalize_country)
    y = (sample_norm != submitter_norm).astype(int).to_numpy()
    groups = sample_norm.to_numpy()
    if y.sum() == 0 or y.sum() == len(y):
        sys.exit("ERROR: target has a single class; nothing to model.")
    n_groups = len(np.unique(groups))
    folds = min(args.folds, n_groups)
    if folds < 2:
        sys.exit(f"ERROR: only {n_groups} sample-country group(s); need >=2.")

    X = build_features(comp, cols)
    cat = ["host_cat", "stratum_cat"]
    num = ["log10_length", "year"]
    pre = ColumnTransformer([
        ("cat", OneHotEncoder(handle_unknown="ignore"), cat),
        ("num", Pipeline([("imp", SimpleImputer(strategy="median")),
                          ("sc", StandardScaler())]), num),
    ])

    model_name, model = make_model(args.seed)
    pipelines = {
        "logistic": Pipeline([("pre", pre),
                              ("clf", LogisticRegression(max_iter=1000,
                                                         random_state=args.seed))]),
        model_name: Pipeline([("pre", pre), ("clf", model)]),
    }

    gkf = GroupKFold(n_splits=folds)
    oof = {name: np.full(len(y), np.nan) for name in pipelines}
    fold_pr = {name: [] for name in pipelines}
    fold_models = {name: [] for name in pipelines}  # (model, test_idx)
    for tr, te in gkf.split(X, y, groups):
        for name, pipe in pipelines.items():
            pipe.fit(X.iloc[tr], y[tr])
            p = pipe.predict_proba(X.iloc[te])[:, 1]
            oof[name][te] = p
            fold_models[name].append((pipe, te))
            if 0 < y[te].sum() < len(te):
                fold_pr[name].append(average_precision_score(y[te], p))

    prevalence = float(y.mean())
    results = {
        "question": "Which record characteristics predict sample-vs-submitter "
                    "country mismatch?",
        "n_input": int(len(df)),
        "n_both_countries_before_fallback_gate": int(n_both),
        "n_excluded_fallback_submitter": int(n_fallback),
        "submitter_source_column": cols["submitter_source"],
        "fallback_gate": ("applied" if cols["submitter_source"] else
                          "NOT APPLIED - no submitter-source column; "
                          "fallback-filled labels cannot be ruled out"),
        "n_comparable": int(len(y)),
        "n_mismatch": int(y.sum()),
        "prevalence": round(prevalence, 4),
        "n_sample_country_groups": int(n_groups),
        "cv": f"GroupKFold({folds}) by sample country",
        "features": list(X.columns),
        "excluded_as_leakage": [cols["submitter"], cols["sample"],
                                cols["accession"]],
        "seed": args.seed,
        "models": {},
    }
    # dummy baseline: constant prevalence
    dummy = np.full(len(y), prevalence)
    results["models"]["dummy_prevalence"] = {
        "pr_auc": round(float(average_precision_score(y, dummy)), 4),
        "brier": round(float(brier_score_loss(y, dummy)), 4),
    }
    for name, p in oof.items():
        results["models"][name] = {
            "pr_auc": round(float(average_precision_score(y, p)), 4),
            "roc_auc": round(float(roc_auc_score(y, p)), 4),
            "brier": round(float(brier_score_loss(y, p)), 4),
            "log_loss": round(float(log_loss(y, np.clip(p, 1e-9, 1 - 1e-9))), 4),
            "fold_pr_auc_mean": round(float(np.mean(fold_pr[name])), 4),
            "fold_pr_auc_sd": round(float(np.std(fold_pr[name])), 4),
        }

    # Out-of-fold permutation importance for the best model: within each test
    # fold, permute one raw feature at a time and measure the PR-AUC drop.
    # (In-sample permutation would reward memorization, e.g. near-unique
    # length values, and is deliberately not used.)
    best = max(oof, key=lambda n: results["models"][n]["pr_auc"])
    rng = np.random.default_rng(args.seed)
    drops = {feat: [] for feat in X.columns}
    for pipe, te in fold_models[best]:
        if not (0 < y[te].sum() < len(te)):
            continue
        base = average_precision_score(y[te], oof[best][te])
        for feat in X.columns:
            for _ in range(10):
                Xp = X.iloc[te].copy()
                Xp[feat] = rng.permutation(Xp[feat].to_numpy())
                drops[feat].append(base - average_precision_score(
                    y[te], pipe.predict_proba(Xp)[:, 1]))
    importance = {feat: {"pr_auc_drop_mean": round(float(np.mean(d)), 4),
                         "pr_auc_drop_sd": round(float(np.std(d)), 4)}
                  for feat, d in drops.items()}
    results["permutation_importance_model"] = best
    results["permutation_importance"] = dict(
        sorted(importance.items(),
               key=lambda kv: -kv[1]["pr_auc_drop_mean"]))
    results["interpretation_guardrail"] = (
        "Predicts attribution discrepancy from record characteristics only; "
        "does not identify movement routes, direction, or mechanisms. "
        "Importance is associational, not causal.")

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "mismatch_model_results.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False))
    oof_df = pd.DataFrame({
        "accession": comp[cols["accession"]].to_numpy() if cols["accession"]
                     else np.arange(len(y)),
        "sample_country": groups, "mismatch": y,
        **{f"p_{name}": p for name, p in oof.items()},
    })
    oof_df.to_csv(out / "mismatch_model_oof.csv", index=False)

    print(f"input n={len(df)}, both-countries n={n_both}, "
          f"excluded fallback-submitter n={n_fallback}"
          + ("" if cols["submitter_source"] else
             " (WARNING: no submitter-source column, gate not applied)"))
    print(f"comparable n={len(y)}, mismatch={y.sum()} ({prevalence:.2%}), "
          f"groups={n_groups}, CV=GroupKFold({folds}) by sample country")
    for name, m in results["models"].items():
        print(f"  {name}: PR-AUC={m['pr_auc']}"
              + (f", ROC-AUC={m['roc_auc']}, Brier={m['brier']}"
                 if "roc_auc" in m else f", Brier={m['brier']}"))
    print(f"  permutation importance [{best}] (OOF PR-AUC drop):",
          {k: v["pr_auc_drop_mean"]
           for k, v in results["permutation_importance"].items()})
    print(f"wrote {out}/mismatch_model_results.json and mismatch_model_oof.csv")


if __name__ == "__main__":
    main()
