
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go

from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

TABLE_DIR = ROOT / "results" / "tables"
REPORT_DIR = ROOT / "reports"
FIGURE_DIR = ROOT / "results" / "figures"

st.set_page_config(
    page_title="TCGA-LAML Multi-Omics",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

RISK_COL = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

AGE_COL = "age_at_initial_pathologic_diagnosis"

RISK_ORDER = [
    "Favorable",
    "Intermediate/Normal",
    "Poor"
]


# ============================================================
# DATA LOADING
# ============================================================

@st.cache_data(show_spinner=False)
def load_csv(path_string):

    path = Path(path_string)

    if not path.exists():
        return None

    try:
        return pd.read_csv(path)
    except Exception:
        return None


def get_data(folder, filename):

    return load_csv(str(folder / filename))


def show_missing(filename):

    st.warning(
        f"Required data file not found or could not be read: "
        f"`{filename}`"
    )


def metric_row(items):

    columns = st.columns(len(items))

    for col, item in zip(columns, items):

        label, value, help_text = item

        col.metric(
            label=label,
            value=value,
            help=help_text
        )


def format_p(value):

    if pd.isna(value):
        return "NA"

    if value < 0.0001:
        return f"{value:.2e}"

    return f"{value:.4f}"


def format_number(value, digits=2):

    if pd.isna(value):
        return "NA"

    return f"{value:,.{digits}f}"


# ============================================================
# LOAD PROJECT DATA
# ============================================================

survival = get_data(
    TABLE_DIR,
    "survival_endpoint_final.csv"
)

risk_data = get_data(
    TABLE_DIR,
    "cytogenetic_risk_patient_data.csv"
)

gene_cox = get_data(
    TABLE_DIR,
    "adjusted_gene_cox_annotated.csv"
)

gene_km = get_data(
    TABLE_DIR,
    "gene_km_results.csv"
)

methylation_clinical = get_data(
    TABLE_DIR,
    "methylation_pca_clinical_matched.csv"
)

rna_pca = get_data(
    TABLE_DIR,
    "rna_pca_common_cohort_scores.csv"
)

methylation_pca = get_data(
    TABLE_DIR,
    "methylation_pca_scores.csv"
)

integrated = get_data(
    TABLE_DIR,
    "integrated_rna_methylation_pca_scores.csv"
)

adjusted_correlations = get_data(
    REPORT_DIR,
    "integrated_adjusted_crossomics_correlations.csv"
)

bootstrap = get_data(
    REPORT_DIR,
    "integrated_crossomics_bootstrap_results.csv"
)

rna_variance = get_data(
    REPORT_DIR,
    "rna_pca_common_cohort_variance.csv"
)

methylation_variance = get_data(
    REPORT_DIR,
    "methylation_pca_variance.csv"
)


# ============================================================
# SIDEBAR
# ============================================================

st.sidebar.title("🧬 TCGA-LAML")

st.sidebar.caption(
    "Integrative Multi-Omics Analysis"
)

st.sidebar.divider()

page = st.sidebar.radio(
    "Navigation",
    [
        "Project Overview",
        "Survival Analysis",
        "Gene Analysis",
        "RNA-seq PCA",
        "DNA Methylation",
        "Multi-Omics Integration"
    ]
)

st.sidebar.divider()

st.sidebar.markdown(
    """
    **Data source**

    The Cancer Genome Atlas (TCGA-LAML)

    **Analysis environment**

    Python | Streamlit | lifelines | Plotly
    """
)

st.sidebar.caption(
    "Research and portfolio project. "
    "Not intended for clinical decision-making."
)


# ============================================================
# PROJECT OVERVIEW
# ============================================================

if page == "Project Overview":

    st.title("TCGA-LAML Multi-Omics Analysis")

    st.markdown(
        """
        An integrative bioinformatics workflow combining
        RNA sequencing, DNA methylation, clinical annotations,
        and survival analysis in Acute Myeloid Leukemia.
        """
    )

    st.divider()

    if survival is not None:

        n_patients = len(survival)

        n_events = int(
            pd.to_numeric(
                survival["OS_event"],
                errors="coerce"
            ).sum()
        )

        n_censored = n_patients - n_events

    else:

        n_patients = 0
        n_events = 0
        n_censored = 0

    if rna_pca is not None:
        n_rna = len(rna_pca)
    else:
        n_rna = 0

    if methylation_pca is not None:
        n_methylation = len(methylation_pca)
    else:
        n_methylation = 0

    metric_row([
        ("Survival patients", f"{n_patients:,}", "Final overall survival cohort"),
        ("Death events", f"{n_events:,}", "Observed deaths"),
        ("Censored", f"{n_censored:,}", "Censored observations"),
        ("RNA PCA cohort", f"{n_rna:,}", "Patients with RNA PCA scores"),
        ("Methylation PCA cohort", f"{n_methylation:,}", "Patients with methylation PCA scores")
    ])

    st.divider()

    st.subheader("Project components")

    col1, col2 = st.columns(2)

    with col1:

        st.markdown(
            """
            **Transcriptomics**

            - RNA-seq expression processing
            - Expression filtering
            - Survival-associated gene screening
            - PCA and dimensionality reduction

            **Clinical analysis**

            - Overall survival
            - Kaplan–Meier analysis
            - Cox regression
            - Cytogenetic risk comparisons
            """
        )

    with col2:

        st.markdown(
            """
            **Epigenomics**

            - HumanMethylation450 beta values
            - CpG missingness filtering
            - Methylation PCA
            - Clinical association analysis

            **Multi-omics integration**

            - Cross-omics PCA correlations
            - Age- and risk-adjusted correlations
            - Bootstrap robustness assessment
            """
        )

    st.divider()

    st.subheader("Data and methodology")

    st.info(
        "All displayed results are loaded from the project CSV outputs. "
        "The dashboard does not perform new statistical model fitting."
    )

    st.markdown(
        """
        **Important limitations**

        - Exploratory analysis in a relatively small cohort.
        - No independent external validation.
        - Gene candidate selection and evaluation used the same cohort.
        - Residual clinical and technical confounding may remain.
        """
    )


# ============================================================
# SURVIVAL ANALYSIS
# ============================================================

elif page == "Survival Analysis":

    st.title("Overall Survival Analysis")

    if survival is None:
        show_missing("survival_endpoint_final.csv")

    else:

        df = survival.copy()

        df["OS_time_days"] = pd.to_numeric(
            df["OS_time_days"],
            errors="coerce"
        )

        df["OS_event"] = pd.to_numeric(
            df["OS_event"],
            errors="coerce"
        )

        df = df.dropna(
            subset=["OS_time_days", "OS_event"]
        )

        metric_row([
            ("Patients", len(df), "Overall survival cohort"),
            ("Deaths", int(df["OS_event"].sum()), "Observed death events"),
            ("Censored", int((df["OS_event"] == 0).sum()), "Censored observations"),
            ("Median observed time", f"{df['OS_time_days'].median():.0f} days", "Raw observed follow-up median")
        ])

        st.divider()

        st.subheader("Overall Kaplan–Meier curve")

        kmf = KaplanMeierFitter()

        kmf.fit(
            durations=df["OS_time_days"],
            event_observed=df["OS_event"],
            label="Overall survival"
        )

        km_table = kmf.survival_function_.reset_index()

        time_column = km_table.columns[0]
        survival_column = km_table.columns[1]

        fig = go.Figure()

        fig.add_trace(
            go.Scatter(
                x=km_table[time_column],
                y=km_table[survival_column],
                mode="lines",
                name="Overall survival",
                line=dict(width=3),
                line_shape="hv"
            )
        )

        fig.update_layout(
            xaxis_title="Time (days)",
            yaxis_title="Survival probability",
            yaxis=dict(range=[0, 1.02]),
            template="plotly_white",
            height=480
        )

        st.plotly_chart(
            fig,
            use_container_width=True
        )

        median_os = kmf.median_survival_time_

        st.metric(
            "Kaplan–Meier median overall survival",
            (
                f"{median_os:.0f} days"
                if np.isfinite(median_os)
                else "Not reached"
            )
        )

        st.caption(
            "The Kaplan–Meier median is not the same as "
            "the median of raw observed follow-up times."
        )

        st.divider()

        st.subheader("Survival by cytogenetic risk")

        if risk_data is None:

            show_missing("cytogenetic_risk_patient_data.csv")

        else:

            risk = risk_data.copy()

            risk["OS_time_days"] = pd.to_numeric(
                risk["OS_time_days"],
                errors="coerce"
            )

            risk["OS_event"] = pd.to_numeric(
                risk["OS_event"],
                errors="coerce"
            )

            risk = risk.dropna(
                subset=[
                    "OS_time_days",
                    "OS_event",
                    RISK_COL
                ]
            )

            risk = risk[
                risk[RISK_COL].isin(RISK_ORDER)
            ]

            fig = go.Figure()

            for group in RISK_ORDER:

                subset = risk[
                    risk[RISK_COL] == group
                ]

                if subset.empty:
                    continue

                fitter = KaplanMeierFitter()

                fitter.fit(
                    subset["OS_time_days"],
                    subset["OS_event"],
                    label=group
                )

                curve = fitter.survival_function_.reset_index()

                fig.add_trace(
                    go.Scatter(
                        x=curve.iloc[:, 0],
                        y=curve.iloc[:, 1],
                        mode="lines",
                        name=group,
                        line_shape="hv"
                    )
                )

            fig.update_layout(
                xaxis_title="Time (days)",
                yaxis_title="Survival probability",
                yaxis=dict(range=[0, 1.02]),
                template="plotly_white",
                height=480
            )

            st.plotly_chart(
                fig,
                use_container_width=True
            )

            if risk[RISK_COL].nunique() >= 2:

                test = multivariate_logrank_test(
                    risk["OS_time_days"],
                    risk[RISK_COL],
                    risk["OS_event"]
                )

                st.metric(
                    "Multigroup log-rank p-value",
                    format_p(test.p_value)
                )

            st.dataframe(
                risk.groupby(RISK_COL)
                .agg(
                    patients=("OS_time_days", "size"),
                    deaths=("OS_event", "sum"),
                    median_observed_days=("OS_time_days", "median")
                )
                .reindex(RISK_ORDER)
                .reset_index(),
                use_container_width=True,
                hide_index=True
            )


# ============================================================
# GENE ANALYSIS
# ============================================================

elif page == "Gene Analysis":

    st.title("Survival-Associated Gene Analysis")

    if gene_cox is None:

        show_missing("adjusted_gene_cox_annotated.csv")

    else:

        genes = gene_cox.copy()

        genes = genes[
            (genes["analysis"] == "all_records")
            & (genes["status"] == "success")
        ].copy()

        genes["gene_FDR_BH"] = pd.to_numeric(
            genes["gene_FDR_BH"],
            errors="coerce"
        )

        genes = genes.sort_values(
            "gene_FDR_BH"
        )

        n_genes = len(genes)

        n_significant = int(
            (genes["gene_FDR_BH"] < 0.05).sum()
        )

        metric_row([
            ("Candidate genes", n_genes, "Adjusted Cox models"),
            ("FDR < 0.05", n_significant, "Primary adjusted analysis"),
            ("Patients", int(genes["n_patients"].max()), "Complete-case model cohort"),
            ("Events", int(genes["n_events"].max()), "Death events")
        ])

        st.divider()

        st.subheader("Top adjusted gene associations")

        display_col = (
            "gene_symbol"
            if "gene_symbol" in genes.columns
            else "gene_name"
        )

        if display_col not in genes.columns:
            display_col = "gene_id"

        genes[display_col] = genes[display_col].fillna(
            genes["gene_id"]
        )

        top = genes.head(20).copy()

        fig = px.bar(
            top.sort_values("gene_HR_per_1SD"),
            x="gene_HR_per_1SD",
            y=display_col,
            orientation="h",
            color="gene_FDR_BH",
            color_continuous_scale="Viridis",
            hover_data=[
                "gene_CI_lower",
                "gene_CI_upper",
                "gene_FDR_BH"
            ],
            labels={
                "gene_HR_per_1SD": "Hazard ratio per 1 SD",
                display_col: "Gene",
                "gene_FDR_BH": "FDR"
            }
        )

        fig.add_vline(
            x=1,
            line_dash="dash",
            line_color="gray"
        )

        fig.update_layout(
            template="plotly_white",
            height=650
        )

        st.plotly_chart(
            fig,
            use_container_width=True
        )

        st.caption(
            "Hazard ratios above 1 indicate higher estimated hazard "
            "per one-standard-deviation increase in expression."
        )

        st.divider()

        st.subheader("Gene-level results table")

        min_fdr = st.slider(
            "Maximum FDR",
            min_value=0.0,
            max_value=0.20,
            value=0.05,
            step=0.005
        )

        filtered = genes[
            genes["gene_FDR_BH"] <= min_fdr
        ]

        columns = [
            "gene_symbol",
            "gene_id",
            "gene_HR_per_1SD",
            "gene_CI_lower",
            "gene_CI_upper",
            "gene_p_value",
            "gene_FDR_BH",
            "concordance_index"
        ]

        columns = [
            col for col in columns
            if col in filtered.columns
        ]

        st.dataframe(
            filtered[columns],
            use_container_width=True,
            hide_index=True
        )

        if gene_km is not None:

            st.divider()

            st.subheader("Gene Kaplan–Meier screening")

            km = gene_km.copy()

            km["logrank_FDR_BH"] = pd.to_numeric(
                km["logrank_FDR_BH"],
                errors="coerce"
            )

            st.metric(
                "Genes significant in median-split KM analysis",
                int((km["logrank_FDR_BH"] < 0.05).sum())
            )

            st.dataframe(
                km.sort_values("logrank_FDR_BH").head(20),
                use_container_width=True,
                hide_index=True
            )

            symbols = sorted(
                km["gene_symbol"].dropna().unique()
            )

            selected_gene = st.selectbox(
                "View gene Kaplan–Meier figure",
                symbols
            )

            selected_row = km[
                km["gene_symbol"] == selected_gene
            ].iloc[0]

            plot_path = Path(
                str(selected_row["plot_file"]).replace("\\", "/")
            )

            if not plot_path.is_absolute():
                plot_path = ROOT / plot_path

            if plot_path.exists():

                st.image(
                    str(plot_path),
                    caption=f"Kaplan–Meier analysis: {selected_gene}",
                    use_container_width=True
                )

            else:

                st.info(
                    f"Plot file not found: {plot_path}"
                )

        st.warning(
            "Candidate genes were selected and evaluated in the same "
            "cohort. Results are exploratory and require external validation."
        )


# ============================================================
# RNA PCA
# ============================================================

elif page == "RNA-seq PCA":

    st.title("RNA-seq Principal Component Analysis")

    if rna_pca is None:

        show_missing("rna_pca_common_cohort_scores.csv")

    else:

        data = rna_pca.copy()

        if methylation_clinical is not None:

            clinical = methylation_clinical[
                [
                    "bcr_patient_barcode",
                    RISK_COL,
                    AGE_COL,
                    "OS_time_days",
                    "OS_event"
                ]
            ].copy()

            clinical = clinical.rename(
                columns={
                    "bcr_patient_barcode": "patient_id"
                }
            )

            data = data.merge(
                clinical,
                on="patient_id",
                how="left",
                validate="one_to_one"
            )

        st.metric(
            "Patients in RNA PCA",
            len(data)
        )

        color_options = ["None"]

        if RISK_COL in data.columns:
            color_options.append(RISK_COL)

        if AGE_COL in data.columns:
            color_options.append(AGE_COL)

        if "OS_event" in data.columns:
            color_options.append("OS_event")

        color_by = st.selectbox(
            "Color samples by",
            color_options
        )

        color_arg = (
            None if color_by == "None"
            else color_by
        )

        fig = px.scatter(
            data,
            x="PC1",
            y="PC2",
            color=color_arg,
            hover_name="patient_id",
            hover_data=[
                col for col in [
                    RISK_COL,
                    AGE_COL,
                    "OS_event"
                ]
                if col in data.columns
            ],
            title="RNA-seq PCA: PC1 vs PC2"
        )

        fig.update_layout(
            template="plotly_white",
            height=550
        )

        st.plotly_chart(
            fig,
            use_container_width=True
        )

        if rna_variance is not None:

            st.subheader("Explained variance")

            st.dataframe(
                rna_variance,
                use_container_width=True,
                hide_index=True
            )


# ============================================================
# DNA METHYLATION
# ============================================================

elif page == "DNA Methylation":

    st.title("DNA Methylation Analysis")

    if methylation_clinical is None:

        show_missing("methylation_pca_clinical_matched.csv")

    else:

        data = methylation_clinical.copy()

        data[AGE_COL] = pd.to_numeric(
            data[AGE_COL],
            errors="coerce"
        )

        data["OS_time_days"] = pd.to_numeric(
            data["OS_time_days"],
            errors="coerce"
        )

        metric_row([
            ("Patients", len(data), "Methylation PCA cohort"),
            ("PC1 variance", "16.39%", "Explained variance"),
            ("PC2 variance", "9.15%", "Explained variance"),
            ("PC1 + PC2", "25.54%", "Cumulative variance")
        ])

        st.divider()

        color_options = [
            RISK_COL,
            AGE_COL,
            "OS_event"
        ]

        selected_color = st.selectbox(
            "Color PCA samples by",
            color_options
        )

        fig = px.scatter(
            data,
            x="PC1",
            y="PC2",
            color=selected_color,
            hover_name="bcr_patient_barcode",
            hover_data=[
                AGE_COL,
                "OS_time_days",
                "OS_event"
            ],
            title="Methylation PCA"
        )

        fig.update_layout(
            template="plotly_white",
            height=550
        )

        st.plotly_chart(
            fig,
            use_container_width=True
        )

        st.divider()

        st.subheader("PC2 versus age")

        fig = px.scatter(
            data,
            x=AGE_COL,
            y="PC2",
            color=RISK_COL,
            hover_name="bcr_patient_barcode",
            trendline="ols",
            title="Methylation PC2 and patient age"
        )

        fig.update_layout(
            template="plotly_white",
            height=450
        )

        st.plotly_chart(
            fig,
            use_container_width=True
        )

        st.caption(
            "The age association is exploratory and does not "
            "establish a causal relationship."
        )

        if methylation_variance is not None:

            st.subheader("Explained variance")

            st.dataframe(
                methylation_variance,
                use_container_width=True,
                hide_index=True
            )


# ============================================================
# MULTI-OMICS INTEGRATION
# ============================================================

elif page == "Multi-Omics Integration":

    st.title("RNA-seq and DNA Methylation Integration")

    if adjusted_correlations is None:

        show_missing(
            "integrated_adjusted_crossomics_correlations.csv"
        )

    else:

        corr = adjusted_correlations.copy()

        corr["adjusted_FDR_BH"] = pd.to_numeric(
            corr["adjusted_FDR_BH"],
            errors="coerce"
        )

        corr["adjusted_partial_r"] = pd.to_numeric(
            corr["adjusted_partial_r"],
            errors="coerce"
        )

        significant = corr[
            corr["adjusted_FDR_BH"] < 0.05
        ]

        metric_row([
            ("Matched patients", int(corr["n_patients"].max()), "Complete-case adjusted cohort"),
            ("PC pairs", len(corr), "RNA and methylation PC pairs"),
            ("Significant pairs", len(significant), "Adjusted FDR < 0.05"),
            ("Bootstrap iterations", 1000, "Resampling iterations")
        ])

        st.divider()

        st.subheader("Adjusted cross-omics correlation matrix")

        matrix = corr.pivot(
            index="RNA_PC",
            columns="Methylation_PC",
            values="adjusted_partial_r"
        )

        matrix = matrix.reindex(
            index=[f"PC{i}" for i in range(1, 11)],
            columns=[f"PC{i}" for i in range(1, 11)]
        )

        fig = px.imshow(
            matrix,
            text_auto=".2f",
            color_continuous_scale="RdBu_r",
            zmin=-1,
            zmax=1,
            aspect="auto",
            labels={
                "x": "Methylation components",
                "y": "RNA components",
                "color": "Partial correlation"
            }
        )

        fig.update_layout(
            template="plotly_white",
            height=650
        )

        st.plotly_chart(
            fig,
            use_container_width=True
        )

        st.caption(
            "Partial Pearson correlations adjusted for age "
            "and cytogenetic risk group."
        )

        st.divider()

        st.subheader("Significant adjusted associations")

        display_cols = [
            "RNA_PC",
            "Methylation_PC",
            "adjusted_partial_r",
            "adjusted_p_value",
            "adjusted_FDR_BH",
            "RNA_PC_variance_percent",
            "Methylation_PC_variance_percent"
        ]

        display_cols = [
            col for col in display_cols
            if col in significant.columns
        ]

        st.dataframe(
            significant.sort_values("adjusted_FDR_BH")[
                display_cols
            ],
            use_container_width=True,
            hide_index=True
        )

        st.divider()

        st.subheader("Bootstrap robustness")

        if bootstrap is None:

            show_missing(
                "integrated_crossomics_bootstrap_results.csv"
            )

        else:

            boot = bootstrap.copy()

            if "bootstrap_CI_excludes_zero" in boot.columns:

                robust_count = int(
                    boot[
                        (
                            boot["original_FDR_significant"] == True
                        )
                        & (
                            boot["bootstrap_CI_excludes_zero"] == True
                        )
                        & (
                            boot["sign_consistency_percent"] >= 95
                        )
                    ].shape[0]
                )

            else:
                robust_count = 0

            st.metric(
                "Significant associations robust to bootstrap",
                f"{robust_count} / {len(significant)}"
            )

            boot_display = [
                "RNA_PC",
                "Methylation_PC",
                "original_partial_r",
                "bootstrap_CI95_lower",
                "bootstrap_CI95_upper",
                "sign_consistency_percent",
                "original_FDR_BH"
            ]

            boot_display = [
                col for col in boot_display
                if col in boot.columns
            ]

            st.dataframe(
                boot.sort_values("original_FDR_BH")[
                    boot_display
                ],
                use_container_width=True,
                hide_index=True
            )

            st.info(
                "All 22 adjusted significant associations showed "
                "bootstrap confidence intervals excluding zero "
                "and at least 95% directional consistency in the "
                "completed analysis."
            )

        st.warning(
            "Bootstrap assesses internal robustness. It does not "
            "replace validation in an independent patient cohort."
        )


# ============================================================
# FOOTER
# ============================================================

st.divider()

st.caption(
    "TCGA-LAML Multi-Omics Analysis Pipeline | "
    "Research and educational use only | "
    "Not a clinical decision-support system"
)
