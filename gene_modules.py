"""Gene module definitions for the ITGAV/YAP cancer signature analysis."""

from __future__ import annotations

from functools import lru_cache
from typing import Iterable

import gseapy as gp


# Curated modules (not from MSigDB)
CURATED_MODULES: dict[str, list[str]] = {
    "integrin_av": [
        "ITGAV",
        "ITGB1",
        "ITGB5",
        "ITGB6",
        "ITGB8",
        "ITGB3",
    ],
    "integrin_a5": [
        "ITGA5",
        "ITGB1",
        "TLN1",
        "PXN",
        "VCL",
    ],
    "fak_adhesion": [
        "PTK2",
        "SRC",
        "BCAR1",
        "TLN1",
        "PXN",
    ],
    "yap_tead_activity": [
        # YAP/TEAD transcriptional output (preferred over YAP1/TEAD mRNA)
        "CCN2",
        "CCN1",
        "ANKRD1",
        "AMOTL2",
        "AXL",
        "THBS1",
        "CTGF",
        "CYR61",
    ],
    "yap_tead_expression": [
        "YAP1",
        "WWTR1",
        "TEAD1",
        "TEAD2",
        "TEAD3",
        "TEAD4",
    ],
    "basal_state": [
        "KRT5",
        "KRT14",
        "KRT6A",
        "KRT17",
        "TP63",
        "ITGA6",
        "ITGB4",
        "NGFR",
        "S100A2",
    ],
    "proliferation_marker": [
        "MKI67",
        "TOP2A",
        "PCNA",
    ],
}

# gseapy MSigDB Hallmark 2020 display names
HALLMARK_MODULES: dict[str, str] = {
    "myc_targets_v1": "Myc Targets V1",
    "myc_targets_v2": "Myc Targets V2",
    "e2f_targets": "E2F Targets",
    "mtorc1_signaling": "mTORC1 Signaling",
    "interferon_gamma_response": "Interferon Gamma Response",
    "interferon_alpha_response": "Interferon Alpha Response",
    "tgf_beta_signaling": "TGF-beta Signaling",
}

# Modules where lower scores support the immunosuppressive hypothesis
INVERSE_MODULES = {
    "interferon_gamma_response",
    "interferon_alpha_response",
}


@lru_cache(maxsize=1)
def _human_hallmark_genesets() -> dict[str, list[str]]:
    library = gp.get_library(name="MSigDB_Hallmark_2020")
    return {name: list(genes) for name, genes in library.items()}


def get_hallmark_genes(display_name: str) -> list[str]:
    genesets = _human_hallmark_genesets()
    if display_name not in genesets:
        raise KeyError(f"Hallmark gene set not found: {display_name}")
    return genesets[display_name]


def build_module_gene_lists() -> dict[str, list[str]]:
    modules = dict(CURATED_MODULES)
    for module_name, display_name in HALLMARK_MODULES.items():
        modules[module_name] = get_hallmark_genes(display_name)
    return modules


def all_query_genes(modules: dict[str, list[str]] | None = None) -> list[str]:
    modules = modules or build_module_gene_lists()
    genes: set[str] = set()
    for gene_list in modules.values():
        genes.update(gene_list)
    return sorted(genes)


def present_genes(genes: Iterable[str], var_names: Iterable[str]) -> list[str]:
    var_set = set(var_names)
    return [gene for gene in genes if gene in var_set]
