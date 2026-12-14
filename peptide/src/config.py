"""Shared settings. The confirmation rule and time windows are fixed here,
before any model is trained, so labels can never depend on model output."""
import datetime as dt

# Peptide -> spellings used to find it in posts, FAERS, and PubMed.
PEPTIDES = {
    # FDA approved (have official labels)
    "teriparatide":  {"approved": True,  "post": ["teriparatide", "forteo", "bonsity"],
                      "faers": ["TERIPARATIDE", "FORTEO"], "pubmed": "teriparatide"},
    "abaloparatide": {"approved": True,  "post": ["abaloparatide", "tymlos"],
                      "faers": ["ABALOPARATIDE", "TYMLOS"], "pubmed": "abaloparatide"},
    "tesamorelin":   {"approved": True,  "post": ["tesamorelin", "egrifta", "tesa"],
                      "faers": ["TESAMORELIN", "EGRIFTA"], "pubmed": "tesamorelin"},
    "bremelanotide": {"approved": True,  "post": ["bremelanotide", "vyleesi", "pt-141", "pt141", "pt 141"],
                      "faers": ["BREMELANOTIDE", "VYLEESI", "PT-141"], "pubmed": "bremelanotide OR PT-141"},
    # Newer FDA approved peptides (approved 2012 to 2021), so the label based evaluation covers more drugs
    "setmelanotide": {"approved": True, "post": ["setmelanotide", "imcivree"],
                      "faers": ["SETMELANOTIDE", "IMCIVREE"], "pubmed": "setmelanotide"},
    "afamelanotide": {"approved": True, "post": ["afamelanotide", "scenesse"],
                      "faers": ["AFAMELANOTIDE", "SCENESSE"], "pubmed": "afamelanotide"},
    "vosoritide":    {"approved": True, "post": ["vosoritide", "voxzogo"],
                      "faers": ["VOSORITIDE", "VOXZOGO"], "pubmed": "vosoritide"},
    "teduglutide":   {"approved": True, "post": ["teduglutide", "gattex", "revestive"],
                      "faers": ["TEDUGLUTIDE", "GATTEX"], "pubmed": "teduglutide"},
    "difelikefalin": {"approved": True, "post": ["difelikefalin", "korsuva"],
                      "faers": ["DIFELIKEFALIN", "KORSUVA"], "pubmed": "difelikefalin"},
    "plecanatide":   {"approved": True, "post": ["plecanatide", "trulance"],
                      "faers": ["PLECANATIDE", "TRULANCE"], "pubmed": "plecanatide"},
    # Not FDA approved, popular online
    "bpc157":        {"approved": False, "post": ["bpc-157", "bpc 157", "bpc157", "bpc"],
                      "faers": ["BPC-157", "BPC 157", "BPC157"], "pubmed": "BPC-157 OR \"BPC 157\" OR \"body protection compound\""},
    "tb500":         {"approved": False, "post": ["tb-500", "tb 500", "tb500", "thymosin beta"],
                      "faers": ["TB-500", "TB 500", "THYMOSIN BETA-4"], "pubmed": "\"thymosin beta-4\" OR TB-500"},
    "ipamorelin":    {"approved": False, "post": ["ipamorelin", "ipa"],
                      "faers": ["IPAMORELIN"], "pubmed": "ipamorelin"},
    "cjc1295":       {"approved": False, "post": ["cjc-1295", "cjc 1295", "cjc1295", "cjc", "mod grf", "modgrf"],
                      "faers": ["CJC-1295", "CJC 1295"], "pubmed": "CJC-1295 OR \"modified GRF\""},
    "ghkcu":         {"approved": False, "post": ["ghk-cu", "ghk cu", "ghkcu", "ghk"],
                      "faers": ["GHK-CU", "COPPER PEPTIDE"], "pubmed": "GHK-Cu OR \"copper peptide\""},
    "melanotan":     {"approved": False, "post": ["melanotan", "mt2", "mt-2", "mt-ii", "mt 2", "mt1", "mt-1"],
                      "faers": ["MELANOTAN", "MELANOTAN II"], "pubmed": "melanotan"},
    "sermorelin":    {"approved": False, "post": ["sermorelin"],
                      "faers": ["SERMORELIN"], "pubmed": "sermorelin"},
    "semax_selank":  {"approved": False, "post": ["semax", "selank"],
                      "faers": ["SEMAX", "SELANK"], "pubmed": "semax OR selank"},
}

# Rolling time split. Each fold: features use only data before the cutoff,
# labels use only data inside the window after it.
FOLDS = {
    "train": {"cutoff": dt.date(2023, 1, 1), "label_end": dt.date(2024, 6, 30)},
    "test":  {"cutoff": dt.date(2024, 7, 1), "label_end": dt.date(2025, 12, 31)},
}
FIRST_DATE = dt.date(2004, 1, 1)

# Confirmation rule (fixed in advance).
# A peptide/symptom pair is CONFIRMED in a fold if, inside the label window, there is
#   (a) at least 1 new PubMed article indexed as a case report / adverse effect paper
#       that mentions both the peptide and the symptom, OR
#   (b) at least FAERS_MIN new FAERS reports listing both the peptide and the symptom.
FAERS_MIN_APPROVED = 3   # Evans criteria: at least 3 reports and PRR >= 2
FAERS_MIN_UNAPPROVED = 1 # unapproved peptides are rarely reported at all
